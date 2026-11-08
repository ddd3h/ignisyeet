// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! CFD aerodynamics mode: wall surface, SU2 cases, post-processing and table assembly.
//!
//! Pipeline: [`mesh`] rebuilds the geometry in gmsh/OpenCASCADE (body of revolution fused with the
//! fins, cut from the farfield half ball) and writes an SU2 mesh; [`runner`] solves the (Mach, alpha)
//! matrix with SU2 (parallel MPI cases, warm starts, resume, progress); [`table`] fills the regular
//! `AeroTable` grid from the solved points; [`forces`] converts SU2 coefficients and adds the hybrid
//! viscous terms; [`convergence`] classifies every solved case from its residual and coefficient history. [`surface`]
//! holds the STL-based wall surface utilities (panel-mesh export, half-model clipping); the meshing path does not use
//! them (see [`mesh`] for why).
//!
//! Frames and sign conventions are documented in [`su2cfg`] and [`forces`].

pub mod asymmetry;
pub mod base_check;
pub mod cad_input;
pub mod case;
pub mod config;
pub mod convergence;
pub mod fidelity;
pub mod forces;
pub mod formulation;
pub mod gci;
pub mod general;
pub mod history;
pub mod mesh;
pub mod outputs;
pub mod quality;
pub mod runner;
pub mod size_bands;
pub mod step_mesh;
pub mod stl_mesh;
pub mod su2cfg;
pub mod surface;
pub mod symmetry;
pub mod table;
#[cfg(test)]
#[path = "../../../testutil/tmp.rs"]
mod test_tmp;
pub mod tip_edges;
pub mod tools;
pub mod wake_box;

pub use config::{
    y_symmetric_layout, z_symmetric_layout, AlphaMode, BaseTreatment, CfdOptions, FinSize, FlowModel, Limiter, Scheme, ShapeSymmetry, StepUnit, StlRemesh,
    SurfaceKind,
};

use aero::{AeroOptions, AeroTable, Extrapolation};
use anyhow::{bail, Result};
use geom::Geometry;
use serde::Serialize;
use std::path::Path;

/// Progress events of [`build_table_with_progress`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CfdStage {
    /// Surface export and volume meshing.
    Mesh,
    /// Case `index` of `total` (0-based) is running at its latest iteration / log10 residual.
    Case {
        index: usize,
        total: usize,
        mach: f64,
        alpha: f64,
        iter: usize,
        residual: f64,
    },
    CaseDone {
        index: usize,
        total: usize,
        mach: f64,
        alpha: f64,
        converged: bool,
    },
    /// Table assembly.
    Table,
    Done,
}

/// A RANS case accepted with a stalled residual (see [`runner::RansVerdict::Stalled`]).
#[derive(Debug, Clone, Default, Serialize)]
pub struct StalledCase {
    pub case: String,
    pub residual_drop: Option<f64>,
}

/// The warning about the RANS cases accepted with a stalled residual (`None` when there is none).
pub fn stalled_warning(stalled: &[StalledCase]) -> Option<String> {
    if stalled.is_empty() {
        return None;
    }
    let list: Vec<String> =
        stalled.iter().map(|c| format!("{} ({} orders below the reference)", c.case, c.residual_drop.map_or("?".to_string(), |d| format!("{d:.1}")))).collect();
    Some(format!(
        "[IY-F508] {} RANS case{} accepted with a stalled residual, not converged (coefficients averaged over two windows; a stalled residual needs only \
         {} orders below the reference, convergence {}): {}; check them in cfd_cases.csv (rans_verdict, residual_drop)",
        stalled.len(),
        if stalled.len() == 1 { "" } else { "s" },
        runner::RANS_STALL_RHO_DROP,
        runner::RANS_RHO_DROP,
        list.join(", ")
    ))
}

/// The mesh of one Mach number of a RANS run (`mach_meshes` of the report).
#[derive(Debug, Clone, Serialize)]
pub struct MachMesh {
    pub mach: f64,
    pub mesh_hash: String,
    pub nodes: usize,
    pub cells: usize,
    /// Taken from an earlier run (the hash matched).
    pub cached: bool,
    /// The statistics of this mesh: first layer height, layers, quality, cell size by distance from the wall.
    pub stats: mesh::MeshStats,
}

/// Summary written to `cfd_report.json`.
#[derive(Debug, Clone, Default, Serialize)]
pub struct CfdReport {
    pub cases: usize,
    pub failed: Vec<(f64, f64)>,
    /// (Mach, alpha) of the cases with coefficients whose status is not converged ([`unconverged_result`], the roll cases
    /// included); `unconverged_cases` names their directories (with sideslip and roll).
    pub unconverged: Vec<(f64, f64)>,
    pub unconverged_cases: Vec<String>,
    /// RANS cases accepted with a stalled residual and the drop of their density residual below the reference \[orders\].
    pub stalled_cases: Vec<StalledCase>,
    /// Convergence classification of every case ([`convergence`]): the number of cases per status and, per case, its
    /// status, the weakest equation, the largest coefficient half-range and the reason. Failed cases are classified
    /// from the history they left.
    pub convergence: convergence::ConvergenceSummary,
    /// The cache key of the configuration without `aero.cfd.size_factor`, set by the caller that knows the configuration. It is
    /// the same for the levels of a grid study, which `ignisyeet cfd-gci` checks.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub family_hash: Option<String>,
    pub wall_seconds: f64,
    /// The convective scheme of the cases (`roe`, `hllc`, `jst`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub scheme: Option<String>,
    /// The slope limiter of the second-order stage in effect (`venkatakrishnan` or `van_albada_edge`, whether the key was set or
    /// the default of the model applies); absent for `scheme = "jst"`, which has none.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub limiter: Option<String>,
    /// The formulation in effect: `true` when the cases were solved in the non-dimensional formulation, `false` in SI units.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub nondimensional: Option<bool>,
    /// Nodes, cells and statistics of the mesh (`mesh_stats.json`: refinement level, quality (SICN, size jump at the layer
    /// top) and the cell size by distance from the wall). RANS holds one mesh per Mach number (`mach_meshes`); these
    /// fields describe the one of the largest Mach number.
    pub mesh_nodes: usize,
    pub mesh_cells: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mesh_stats: Option<mesh::MeshStats>,
    /// RANS: the mesh of every Mach number, in increasing order (empty for Euler, whose one mesh is `mesh_stats`).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub mach_meshes: Vec<MachMesh>,
    /// Sum of the per-case wall times (cases run concurrently).
    pub case_seconds: f64,
    /// Failed cases bridged by interpolation.
    pub filled: Vec<(f64, f64)>,
    /// `alpha_mode`: `mirror`, `offset` or `single`.
    pub alpha_mode: String,
    /// Measured alpha = 0 asymmetry per Mach (`CN`, nose moment \[m\]; the body is symmetric, so the true
    /// values are 0). Removed in `offset` mode, only reported in `mirror` mode.
    pub asymmetry: Vec<table::Asymmetry>,
    /// Lateral force at alpha = beta = 0 relative to CN at 4 deg per Mach (accuracy indicator, see [`asymmetry`]).
    pub zero_angle: Vec<asymmetry::ZeroAngle>,
    /// Resolved MPI ranks per case, concurrent cases and the estimated memory per case \[bytes\].
    pub ranks_per_case: usize,
    pub parallel_cases: usize,
    pub bytes_per_case: u64,
    /// RANS: estimated y+ of the first cell centre of the wall mesh (see [`mesh::wall_yplus`]; the same at every Mach number).
    pub est_wall_yplus: Option<f64>,
    /// `axisymmetric` or `general`.
    pub table_kind: String,
    /// Resolved shape symmetry (`axisymmetric`, `pitch_plane`, `none`) and domain (`half`, `full`).
    pub shape_symmetry: String,
    pub domain: String,
    pub betas_deg: Vec<f64>,
    /// Case directories of failed cases.
    pub failed_cases: Vec<String>,
    /// General table: the angle region that comes from CFD; everywhere else the Barrowman model,
    /// offset-matched at the boundary of the region.
    pub cfd_region: Option<general::Region>,
    pub model_outside_cfd_region: bool,
    /// Roll damping per Mach number: CFD value, Barrowman value, which one the table uses and why.
    pub clp: Vec<general::ClpEntry>,
    /// `cfd` (all Mach numbers), `barrowman` (not solved or all rejected) or `mixed`.
    pub clp_source: String,
    /// Slopes at zero angle (diagnostics: they are not inputs of a general table).
    pub diagnostics: Vec<general::Slopes>,
    /// General table without sideslip data: the yaw damping sums equal the pitch sums.
    pub yaw_damping_from_pitch: bool,
    /// Fin cant \[deg\] contained in the CFD geometry (reference of the roll forcing).
    pub fin_cant_ref_deg: f64,
    pub base_treatment: Option<String>,
    pub warnings: Vec<String>,
    /// STL surface: geometry fidelity of the CFD wall (see [`fidelity`]).
    pub fidelity: Option<serde_json::Value>,
    /// STL / STEP surface: mirror-symmetry check of the shape and the domain chosen from it.
    pub symmetry_check: Option<serde_json::Value>,
    /// STEP surface: import, registration against the STL, details and domain ([`step_mesh::StepMeshInfo`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub step: Option<serde_json::Value>,
    /// The table is constant (edge value held) above this Mach number: the highest solved one, set only when the
    /// table grid extends beyond it. CFD tables are never extrapolated in Mach.
    pub mach_clamped_above: Option<f64>,
    /// Same below the lowest solved Mach number.
    pub mach_clamped_below: Option<f64>,
    /// RANS: per solved case the CFD wall / base axial coefficients (per-marker history columns) next to the
    /// Barrowman friction and base values. Empty for Euler.
    #[serde(default)]
    pub axial_breakdown: Vec<forces::AxialReportEntry>,
    /// RANS: the source and label of the base drag of the table and, per Mach number, the CFD base force against the model
    /// base with the gates of a single run ([`base_check`]); the same record is in the provenance of the table.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub base_crosscheck: Option<aero::quality::BaseProvenance>,
    /// The CFD axial coefficient and every empirical increment of the table nodes (for `aero_drag_cfd.csv`, see
    /// [`forces::AxialRow`]); not part of `cfd_report.json`.
    #[serde(skip)]
    pub axial: Vec<forces::AxialRow>,
}

/// The error of a run whose cases were solved but whose table could not be built (for example `IY-F004`: every case at an edge
/// Mach number failed), with the report of the run up to the table: the cases, their classification (failed cases included),
/// the meshes and the warnings. The caller writes it as `cfd_report.json` (`cfd_cases.csv` is written by the run itself), so
/// that a failed run leaves the same record of its cases as a finished one. Find it with
/// `anyhow::Error::downcast_ref::<TableFailure>()`; its `Display` is the message of the error.
#[derive(Debug)]
pub struct TableFailure {
    pub message: String,
    pub report: Box<CfdReport>,
}

impl std::fmt::Display for TableFailure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for TableFailure {}

/// The warnings of the run for the cases that ran past their stop decision (IY-F530: the SU2 processes could not be asked to
/// finish): first a count with the iterations beyond the decisions in all, then a line per case. They add up the extra
/// core-hours that would otherwise show only in the log of each case. Empty when there is none.
pub fn ran_on_warnings(results: &[runner::CaseOutcome]) -> Vec<String> {
    let cases: Vec<(String, usize, usize)> = results
        .iter()
        .filter_map(|o| {
            let r = o.result.as_ref()?;
            r.warnings.iter().any(|w| w.starts_with("[IY-F530]")).then(|| (o.spec.dir_name(), r.convergence.rows_judged, r.iterations))
        })
        .collect();
    if cases.is_empty() {
        return Vec::new();
    }
    let extra: usize = cases.iter().map(|c| c.2.saturating_sub(c.1)).sum();
    let mut out = vec![format!(
        "[IY-F530] {} of {} cases ran past their stop decision because the SU2 processes could not be found among the children of the MPI launcher: {extra} iterations more than decided in all",
        cases.len(),
        results.len()
    )];
    out.extend(cases.iter().map(|(case, decided, ended)| format!("[IY-F530] case {case}: decided at iteration {decided}, ran to iteration {ended}")));
    out
}

/// `error` as a [`TableFailure`] carrying `report` with the warnings the run would have ended with.
fn table_failure(error: anyhow::Error, report: &CfdReport) -> anyhow::Error {
    let mut report = report.clone();
    report.warnings.extend(stalled_warning(&report.stalled_cases));
    report.warnings.extend(convergence::not_converged_warning(&report.convergence));
    anyhow::Error::new(TableFailure { message: format!("{error:#}"), report: Box::new(report) })
}

/// Message of the missing-tools error.
pub fn not_installed_message(report: &tools::ToolReport, opt: &CfdOptions) -> String {
    let lines: Vec<String> = report.missing(opt).iter().map(|t| format!("  - {}: {}", t.name, t.problem.as_deref().unwrap_or("unusable"))).collect();
    format!("[IY-F001] SU2 is not installed ({})\n{}", tools::INSTALL_HINT, lines.join("\n"))
}

/// `msg` with the scope text placed after its leading `[IY-Xnnn]` code: `[IY-F002] aero.cfd: text`. A message that
/// already starts with the scope, or has no code, only gets the scope in front.
pub fn scoped(scope: &str, msg: &str) -> String {
    let (code, rest) = match msg.strip_prefix("[IY-").and_then(|b| b.split_once("] ")) {
        Some((c, r)) => (Some(format!("[IY-{c}] ")), r),
        None => (None, msg),
    };
    let rest = if scope.is_empty() || rest.starts_with(scope) { rest.to_string() } else { format!("{scope} {rest}") };
    format!("{}{rest}", code.unwrap_or_default())
}

/// A user-visible line `level[IY-Xnnn]: scope text` (`level: scope text` for an uncoded message), as printed by the CLI.
pub fn coded_line(level: &str, scope: &str, msg: &str) -> String {
    let s = scoped(scope, msg);
    match s.strip_prefix("[IY-").and_then(|b| b.split_once("] ")) {
        Some((c, r)) => format!("{level}[IY-{c}]: {r}"),
        None => format!("{level}: {s}"),
    }
}

/// Fails with the "not installed" error unless SU2, MPI (for more than one rank) and gmsh work.
pub fn check_tools(opt: &CfdOptions) -> Result<tools::ToolReport> {
    let r = tools::check_tools(opt, &[]);
    if !r.ready(opt) {
        bail!("{}", not_installed_message(&r, opt));
    }
    Ok(r)
}

/// The options with every automatic choice made.
///
/// * `shape_symmetry`: for the rebuilt geometry `auto` is `axisymmetric` (the table is roll-averaged) unless
///   sideslip is solved, where the fin layout decides (`axisymmetric`: symmetric about y = 0 and z = 0,
///   `pitch_plane`: about y = 0 only, else `none`). For an STL or STEP surface it stays as configured: the symmetry is
///   resolved from the shape by [`stl_mesh::ensure_mesh_stl`] and [`step_mesh::ensure_mesh_step`]
///   ([`symmetry::decide`]).
/// * `symmetry` (the SU2 half domain) is kept only with a layout symmetric about y = 0 (rebuilt geometry), a shape
///   symmetry that includes y = 0, `betas_deg = [0]` and no roll cases; otherwise the full domain is solved (the
///   mesher mirrors the half mesh when the layout is symmetric, else it uses a box farfield).
/// * `z_mirror_mesh` stays on only for layouts symmetric about both planes.
pub fn resolve_options(geom: &Geometry, cfd: &CfdOptions) -> CfdOptions {
    let mut o = cfd.clone();
    let stl = o.surface_is_user_shape();
    let (count, roll) = mesh::cad_description(geom).1.map_or((0, 0.0), |f| (f.count, cfd.fin_roll_deg));
    let (ysym, zsym) = (y_symmetric_layout(count, roll), z_symmetric_layout(count, roll));
    let sideslip = o.betas_deg.iter().any(|&b| b != 0.0);
    let shape = match o.shape_symmetry {
        Some(s) if s != ShapeSymmetry::Auto => s,
        _ if sideslip => match (ysym, zsym) {
            (true, true) => ShapeSymmetry::Axisymmetric,
            (true, false) => ShapeSymmetry::PitchPlane,
            _ => ShapeSymmetry::None,
        },
        _ => ShapeSymmetry::Axisymmetric,
    };
    if !stl {
        o.shape_symmetry = Some(shape);
        // The RANS boundary-layer mesh is not exactly z-symmetric, so the -alpha cases are solved, not mirrored.
        o.z_mirror_mesh = o.z_mirror_mesh && ysym && zsym && o.model != FlowModel::Rans;
        o.symmetry = o.symmetry && ysym && shape != ShapeSymmetry::None && !sideslip && !o.roll_damping;
    }
    o
}

/// Reference dimensions of the full rocket for the SU2 configuration.
pub fn ref_dims(geom: &Geometry) -> su2cfg::RefDims {
    su2cfg::RefDims { length: 2.0 * geom.ref_radius, area: geom.ref_area }
}

/// Compute resources the caller grants to the CFD mode.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ResourceBudget {
    /// Maximum number of CPU threads (MPI ranks across all concurrent cases, gmsh threads).
    pub threads: usize,
    /// Memory budget for the concurrent SU2 runs (`resources.memory_gb`); `None` = the memory available to this
    /// process ([`panel::memory::available`]: available memory, cgroup limit, address-space limit).
    pub memory_bytes: Option<u64>,
}

impl Default for ResourceBudget {
    fn default() -> Self {
        Self { threads: std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1), memory_bytes: None }
    }
}

/// Resolved parallelism of the runner.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct RunPlan {
    pub ranks: usize,
    pub parallel: usize,
    /// Estimated memory of one case \[bytes\].
    pub bytes_per_case: u64,
    /// Adjustments made to the requested values.
    pub notes: Vec<String>,
    /// Memory budget in effect \[bytes\] and its source (`None`: no budget known, the memory is not checked).
    pub memory: Option<(u64, String)>,
    /// Set when a single case is estimated to need more than the memory budget: the reason the run is refused.
    pub over_budget: Option<String>,
}

/// Estimated SU2 memory of one case with `cells` volume cells on `ranks` ranks (Euler: per cell; RANS: per node
/// from `nodes`, or from [`estimate_nodes`] when `nodes` is 0).
///
/// Measured (SU2 8.3, Euler, Roe + MUSCL, implicit FGMRES/ILU, tetrahedra, 4 ranks, peak RSS per
/// rank from `/usr/bin/time -v`): 87 MB at 80 k cells, 165 MB at 197 k cells and 819 MB at 941 k cells
/// (largest rank), i.e. about 40 MB per rank plus 3.3 kB per cell (summed over ranks). SU2 stores the
/// solution, gradients and linear system per node, so RANS (turbulence variable, wall-distance field, a larger linear
/// system) is estimated per mesh node, [`RANS_BYTES_PER_NODE`]; prism boundary-layer meshes have many more cells per
/// node than the 5.5 of a tetrahedral mesh, so a per-cell figure would overestimate them.
pub fn case_memory_bytes_mesh(model: FlowModel, cells: usize, nodes: usize, ranks: usize) -> u64 {
    let per_mesh = match model {
        FlowModel::Euler => EULER_BYTES_PER_CELL * cells as f64,
        // Never below the Euler figure of the same mesh (the RANS state is a superset of the Euler one).
        FlowModel::Rans => (RANS_BYTES_PER_NODE * if nodes > 0 { nodes } else { estimate_nodes(cells) } as f64).max(EULER_BYTES_PER_CELL * cells as f64),
    };
    (ranks as f64 * 40e6 + per_mesh) as u64
}

/// [`case_memory_bytes_mesh`] without a node count.
pub fn case_memory_bytes(model: FlowModel, cells: usize, ranks: usize) -> u64 {
    case_memory_bytes_mesh(model, cells, 0, ranks)
}

/// Node count of a tetrahedral mesh with `cells` cells (about 5.5 cells per node). A prism stack has about one
/// node per cell; pass the real count from the mesh statistics for such meshes.
pub fn estimate_nodes(cells: usize) -> usize {
    (cells as f64 / 5.5).round() as usize
}

pub const EULER_BYTES_PER_CELL: f64 = 3.3e3;
/// RANS bytes per mesh node (summed over ranks). Measured (SU2 8.3, SA, Roe + MUSCL with the edge-based Van Albada
/// limiter, FGMRES/ILU, prism boundary layer + tetrahedra, peak RSS minus 40 MB per rank): 10.50 kB at 348 k nodes,
/// 10.10 kB at 580 k, 10.19 kB at 787 k and 10.22 kB at 1.05 M nodes (4 ranks each; doc/data/cfd/rans_memory.csv);
/// 12 kB keeps a margin of about 14 % over the largest. The Venkatakrishnan limiter, the RANS default, allocates three more
/// arrays of 7 doubles per node (limiter, maximum, minimum of the 3-D primitive gradients), 168 B per node, about 1.6 % of
/// the measured value (calculated from the SU2 source, not measured), well inside the margin. The formulation
/// (`nondimensional`) changes no array.
pub const RANS_BYTES_PER_NODE: f64 = 12e3;

/// Resolves `ranks_per_case` / `parallel_cases` (0 = auto) against the budget.
///
/// * auto ranks: `min(4, threads)`; auto parallel: `threads / ranks`.
/// * `ranks x parallel` is capped to `threads`: `parallel` is reduced first, then `ranks`.
/// * memory budget: `memory_bytes`, or without it the memory available to this process
///   ([`panel::memory::available`]); `parallel` is reduced until the estimated memory of the concurrent cases fits.
///   When even one case exceeds the budget, [`RunPlan::over_budget`] says so and the run is refused.
/// * `parallel` never exceeds the number of cases.
pub fn plan_resources(opt: &CfdOptions, budget: &ResourceBudget, cells: usize, n_cases: usize) -> RunPlan {
    plan_resources_mesh(opt, budget, cells, 0, n_cases)
}

/// [`plan_resources_mesh`] for a run that holds several meshes (RANS: one per Mach number). The cases of different Mach
/// numbers run side by side, each with its own mesh, so the memory of a case is that of the mesh that needs the most:
/// `meshes` are the (cells, nodes) of the meshes, the largest estimate decides, so that `parallel_cases` cases of any
/// mix of Mach numbers fit. One mesh gives [`plan_resources_mesh`].
pub fn plan_resources_meshes(opt: &CfdOptions, budget: &ResourceBudget, meshes: &[(usize, usize)], n_cases: usize) -> RunPlan {
    let (cells, nodes) = meshes.iter().copied().max_by_key(|&(c, n)| case_memory_bytes_mesh(opt.model, c, n, 1)).unwrap_or((0, 0));
    plan_resources_mesh(opt, budget, cells, nodes, n_cases)
}

/// [`plan_resources`] with the node count of the mesh (0 = estimate from `cells`).
pub fn plan_resources_mesh(opt: &CfdOptions, budget: &ResourceBudget, cells: usize, nodes: usize, n_cases: usize) -> RunPlan {
    let available = if budget.memory_bytes.is_none() { panel::memory::available() } else { None };
    plan_resources_with(opt, budget, cells, nodes, n_cases, available)
}

/// [`plan_resources_mesh`] with the memory available to this process given (used when `budget.memory_bytes` is
/// `None`; `None` here as well: the memory is not checked).
pub fn plan_resources_with(
    opt: &CfdOptions,
    budget: &ResourceBudget,
    cells: usize,
    nodes: usize,
    n_cases: usize,
    available: Option<panel::memory::Available>,
) -> RunPlan {
    let threads = budget.threads.max(1);
    let mut notes = Vec::new();
    let mut ranks = if opt.ranks_per_case == 0 { threads.min(4) } else { opt.ranks_per_case };
    let mut parallel = if opt.parallel_cases == 0 { (threads / ranks).max(1) } else { opt.parallel_cases };
    if ranks > threads {
        notes.push(format!("ranks_per_case reduced from {ranks} to {threads} (thread budget)"));
        ranks = threads;
    }
    if ranks * parallel > threads {
        let p = (threads / ranks).max(1);
        notes.push(format!("parallel_cases reduced from {parallel} to {p} (thread budget {threads})"));
        parallel = p;
    }
    parallel = parallel.min(n_cases.max(1));
    let per = case_memory_bytes_mesh(opt.model, cells, nodes, ranks);
    let memory = match budget.memory_bytes {
        Some(b) => Some((b, "resources.memory_gb".to_string())),
        None => available.map(|a| (a.bytes, a.source)),
    };
    let mut over_budget = None;
    if let Some((mem, source)) = &memory {
        let gb = |b: u64| b as f64 / 1e9;
        let fit = ((mem / per.max(1)) as usize).max(1);
        if fit < parallel {
            notes.push(format!(
                "parallel_cases reduced from {parallel} to {fit} (memory budget {:.1} GB from {source}, about {:.1} GB per case)",
                gb(*mem),
                gb(per)
            ));
            parallel = fit;
        }
        if per > *mem {
            let nodes_text = if nodes > 0 { format!("{nodes} nodes") } else { format!("about {} nodes", estimate_nodes(cells)) };
            over_budget = Some(format!(
                "[IY-F002] a single CFD case needs about {:.1} GB ({} on {cells} cells / {nodes_text}, {ranks} ranks), more than the memory budget \
                 of {:.1} GB ({source}); use a coarser mesh (a larger wall_size{}) or fewer ranks_per_case (about 40 MB each){}",
                gb(per),
                if opt.model == FlowModel::Rans { "RANS" } else { "Euler" },
                gb(*mem),
                if opt.model == FlowModel::Rans { format!(", RANS default {} m", config::RANS_DEFAULT_WALL_SIZE) } else { String::new() },
                if budget.memory_bytes.is_some() {
                    ", or raise resources.memory_gb"
                } else {
                    ", or set resources.memory_gb when more memory can be freed for the run"
                }
            ));
        }
    }
    RunPlan { ranks, parallel, bytes_per_case: per, notes, memory, over_budget }
}

/// Some RANS case has no per-marker `CFx` columns: its axial coefficient is the monitored total, base cap included (the
/// tests build their tables with it; the run takes [`marker_columns`]).
#[cfg(test)]
pub(crate) fn rans_markers_missing<'a>(results: impl Iterator<Item = &'a case::CaseResult>) -> bool {
    marker_columns(results) != MarkerColumns::Present
}

/// Whether the histories of the RANS cases of a run have the per-marker `CFx` columns.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum MarkerColumns {
    /// Every case has them (or no case has an axial record: Euler).
    Present,
    /// Some cases have them and some do not (IY-F505, with IY-F506).
    Partial,
    /// No case has them (IY-F506).
    Absent,
}

/// The [`MarkerColumns`] of the results of a run.
pub(crate) fn marker_columns<'a>(results: impl Iterator<Item = &'a case::CaseResult>) -> MarkerColumns {
    let (mut with, mut without) = (0usize, 0usize);
    for a in results.filter_map(|r| r.axial) {
        if a.markers_missing {
            without += 1;
        } else {
            with += 1;
        }
    }
    match (with, without) {
        (_, 0) => MarkerColumns::Present,
        (0, _) => MarkerColumns::Absent,
        _ => MarkerColumns::Partial,
    }
}

/// The warnings of a RANS run about the per-marker `CFx` columns: IY-F505 when some cases have them and some do not (the table
/// takes the base from CFD for all of them), IY-F506 whenever a case has none (its axial force is the monitored total).
pub(crate) fn marker_warnings(markers: MarkerColumns) -> Vec<String> {
    let f505 = "[IY-F505] RANS: some cases have no per-marker CFx columns; the table takes the base from CFD for all of them";
    let f506 = "[IY-F506] RANS: the history has no per-marker CFx(wall) column; the axial force is the monitored total, which includes the base cap";
    match markers {
        MarkerColumns::Present => vec![],
        MarkerColumns::Partial => vec![f505.into(), f506.into()],
        MarkerColumns::Absent => vec![f506.into()],
    }
}

/// A case that has coefficients and whose status ([`quality::case_status`], the one it gives the nodes that depend on it) is not
/// converged: a RANS case accepted with a stalled residual, as a limit cycle or kept without meeting the acceptance rule, or any
/// case whose history is classified as not converged (an Euler case kept as practically converged with a history classified
/// `converged` is not one). A roll case of `roll_damping` is judged the same way, although no node of the table depends on it.
pub fn unconverged_result(r: &runner::CaseOutcome) -> bool {
    r.result.is_some() && quality::case_status(r).is_unconverged()
}

/// The cases of a run that `unconverged` and `unconverged_cases` of the report list ([`unconverged_result`]), in run order.
fn unconverged_list(results: &[runner::CaseOutcome]) -> impl Iterator<Item = &runner::CaseOutcome> {
    results.iter().filter(|r| unconverged_result(r))
}

/// The table takes the base term from the CFD axial coefficients (no Barrowman base on top): `rans_base = "cfd"`,
/// or a case whose axial coefficient is the total (a Barrowman base on top would count the base twice).
pub(crate) fn table_base_from_cfd(rans_base_cfd: bool, markers_missing: bool) -> bool {
    rans_base_cfd || markers_missing
}

/// Why the table takes the base term from CFD ([`table_base_from_cfd`]), as the base record names it: `rans_base = "cfd"`
/// first, else histories without the per-marker columns, named by the warning the run gives ([`marker_warnings`]: IY-F505 when
/// only some cases lack them, IY-F506 when all do); `None` when the base is the model's.
pub(crate) fn base_cause(rans_base_cfd: bool, markers: MarkerColumns) -> Option<&'static str> {
    match (rans_base_cfd, markers) {
        (true, _) => Some(base_check::CAUSE_CONFIGURED),
        (false, MarkerColumns::Partial) => Some(base_check::CAUSE_MARKERS_MISSING),
        (false, MarkerColumns::Absent) => Some(base_check::CAUSE_MARKERS_ABSENT),
        (false, MarkerColumns::Present) => None,
    }
}

/// Per-case axial breakdown of the RANS report, from the per-marker values stored with each case.
fn axial_breakdown(results: &[runner::CaseOutcome], model: &aero::AeroModel, fin_edges_in_cfd: bool) -> Vec<forces::AxialReportEntry> {
    results
        .iter()
        .filter(|r| !r.spec.is_roll())
        .filter_map(|r| {
            let a = r.result.as_ref()?.axial?;
            let m = forces::MarkerCoeffs { wall_cfx: a.wall_cfx, base_cfx: a.base_cfx, ..Default::default() };
            let mut e = forces::AxialReportEntry::new(model, r.spec.mach, r.spec.alpha_deg, &m, false, fin_edges_in_cfd);
            e.base_from_cfd = a.base_in_cfx;
            if a.base_in_cfx {
                e.fin_te_base_increment = 0.0;
            }
            Some(e)
        })
        .collect()
}

/// Working directory of the CFD cases (`<out_dir>/<workdir>`).
pub fn work_dir(cfd: &CfdOptions, out_dir: &Path) -> std::path::PathBuf {
    let w = out_dir.join(&cfd.workdir);
    std::path::absolute(&w).unwrap_or(w)
}

/// Wall surface for the options: panel mesh or STL, clipped to the half model when `symmetry`.
pub fn prepare_surface(geom: &Geometry, cfd: &CfdOptions, raw: Option<&[geom::stl::Triangle]>) -> Result<surface::WallSurface> {
    let s = surface::build_surface(geom, cfd, raw)?;
    if cfd.symmetry {
        surface::half_surface(&s, geom.length)
    } else {
        Ok(s)
    }
}

/// Meshes the rebuilt geometry, the STL surface or the CAD B-rep according to `cfd.surface` (`raw`: the STL in metres for
/// `stl` and `step`), one mesh per entry of `machs` ([`mesh::mesh_machs`]: every Mach number for RANS, one mesh for all
/// of them for Euler). Returns the meshes in the order of `machs` and the options to run with: for an STL or STEP surface
/// the symmetry is resolved from the shape.
fn ensure_mesh_any(
    cfd: &CfdOptions,
    geom: &Geometry,
    raw: Option<&[geom::stl::Triangle]>,
    atm: &aero::atmosphere::Atmosphere,
    work: &Path,
    threads: usize,
    machs: &[f64],
) -> Result<(Vec<mesh::MeshResult>, CfdOptions)> {
    match cfd.surface {
        SurfaceKind::Stl => {
            let raw = raw.ok_or_else(|| anyhow::anyhow!("[IY-F005] surface = \"stl\" needs the STL triangles"))?;
            let (m, resolved) = stl_mesh::ensure_mesh_stl(cfd, geom, raw, work, threads)?;
            Ok((vec![m], resolved))
        }
        SurfaceKind::Step => step_mesh::ensure_mesh_step(
            cfd,
            geom,
            raw.ok_or_else(|| anyhow::anyhow!("[IY-F006] surface = \"step\" needs the STL triangles (the registration reference)"))?,
            atm,
            machs,
            work,
            threads,
        ),
        SurfaceKind::PanelMesh => {
            // The near-wake box: asked for, and a base plane of the shape to start it at (the same for every Mach number).
            if let Some(why) = cfd.refines_wake().then(|| wake_box::applicability(geom, None)).and_then(|a| match a {
                wake_box::Applicability::NotApplicable(why) => Some(why),
                wake_box::Applicability::Applicable => None,
            }) {
                eprintln!("note: aero.cfd: the near-wake refinement is not applied: {why}");
            }
            let mut meshes = Vec::new();
            for (i, &mach) in machs.iter().enumerate() {
                let m = mesh::ensure_mesh(cfd, geom, atm, mach, work, threads).map_err(|e| {
                    if cfd.model == FlowModel::Rans {
                        mesh::mesh_error_at(e, mach)
                    } else {
                        e
                    }
                })?;
                if let Some(w) = m.stats.wake_refinement.as_ref().filter(|w| w.is_applied()) {
                    eprintln!("note: aero.cfd: RANS mesh of M = {mach}: {}", w.summary());
                }
                if m.mach.is_some() && machs.len() > 1 {
                    eprintln!("{}", mesh::mach_mesh_note(mach, i, machs.len(), &m.stats, m.cached));
                }
                let mut m = m;
                if cfd.tip_refinement_enabled() {
                    m.stats.tip_refinement = Some(tip_edges::TipRecord::not_applicable(
                        "the rebuilt geometry (surface = \"cad\") is meshed without it: the fin tip faces are found among the faces of a CAD B-rep (surface = \"step\")",
                    ));
                }
                meshes.push(m);
            }
            Ok((meshes, cfd.clone()))
        }
    }
}

/// Surface export and volume meshing of the reference mesh only (`cfd-check --mesh`): the mesh of the largest Mach number
/// of `cfd.machs` for RANS (a run builds one mesh per Mach number, [`mesh::mesh_machs`]; the largest has the thinnest first
/// layer and the most layers, and in practice the most nodes, but a run plans on the largest estimate of all its meshes,
/// [`plan_resources_meshes`]), the mesh of the run for Euler. [`mesh_for_mach`] builds the mesh of a given Mach number.
pub fn mesh_only(
    geom: &Geometry,
    cfd: &CfdOptions,
    aero: &AeroOptions,
    out_dir: &Path,
    budget: &ResourceBudget,
    raw: Option<&[geom::stl::Triangle]>,
) -> Result<mesh::MeshResult> {
    let mach = cfd.machs.iter().copied().fold(0.0, f64::max);
    mesh_for_mach(geom, cfd, aero, out_dir, budget, raw, mach)
}

/// The mesh of the Mach number `mach` alone: what a run builds for the cases of that Mach number. For RANS it is a
/// function of the geometry, the mesh options and `mach`, whatever `cfd.machs` holds; Euler ignores `mach`.
pub fn mesh_for_mach(
    geom: &Geometry,
    cfd: &CfdOptions,
    aero: &AeroOptions,
    out_dir: &Path,
    budget: &ResourceBudget,
    raw: Option<&[geom::stl::Triangle]>,
    mach: f64,
) -> Result<mesh::MeshResult> {
    let (mut meshes, _) = meshes_of(geom, cfd, aero, out_dir, budget, raw, Some(mach))?;
    Ok(meshes.remove(0))
}

/// The meshes a run builds before its first case (what [`build_table_with_progress`] does first): one per Mach number of
/// `cfd.machs` for RANS, made one after the other in increasing Mach order, and the one mesh of the run for Euler. With the
/// options resolved against the shape, as the run uses them.
pub fn run_meshes(
    geom: &Geometry,
    cfd: &CfdOptions,
    aero: &AeroOptions,
    out_dir: &Path,
    budget: &ResourceBudget,
    raw: Option<&[geom::stl::Triangle]>,
) -> Result<(Vec<mesh::MeshResult>, CfdOptions)> {
    meshes_of(geom, cfd, aero, out_dir, budget, raw, None)
}

/// [`run_meshes`], or with `only` the mesh of that one Mach number.
fn meshes_of(
    geom: &Geometry,
    cfd: &CfdOptions,
    aero: &AeroOptions,
    out_dir: &Path,
    budget: &ResourceBudget,
    raw: Option<&[geom::stl::Triangle]>,
    only: Option<f64>,
) -> Result<(Vec<mesh::MeshResult>, CfdOptions)> {
    cfd.validate()?;
    let cfd = &resolve_options(geom, cfd);
    check_tools(cfd)?;
    let atm = aero.atmosphere.at(aero.reference_altitude);
    let machs = only.map_or_else(|| mesh::mesh_machs(cfd), |m| vec![m]);
    ensure_mesh_any(cfd, geom, raw, &atm, &work_dir(cfd, out_dir), budget.threads, &machs)
}

/// The lines `cfd-check --mesh` prints under the reference mesh of a RANS run of several Mach numbers (`heights` from
/// [`rans_first_heights`], `shown` the Mach number of the mesh above them): that a run builds one mesh per Mach number and
/// what each one's first layer is. Empty for one Mach number or none.
pub fn rans_mesh_notes(heights: &[(f64, f64, usize)], shown: f64) -> Vec<String> {
    if heights.len() < 2 {
        return Vec::new();
    }
    let mut lines = vec![format!(
        "  RANS: a run builds one mesh per Mach number (in <workdir>/mesh-M<mach>/); the mesh above is that of M = {shown}, the largest. First layer of each:"
    )];
    lines.extend(heights.iter().map(|&(m, h, n)| format!("    M = {m}: first height {h:.2e} m, {n} prism layers")));
    lines
}

/// The first layer height \[m\] and layer count of the RANS mesh of each Mach number of `cfd.machs` (no meshing: the
/// layer law of [`mesh::bl_params`]). Empty for Euler. `cfd-check --mesh` lists them next to the reference mesh.
pub fn rans_first_heights(geom: &Geometry, cfd: &CfdOptions, aero: &AeroOptions) -> Vec<(f64, f64, usize)> {
    if cfd.model != FlowModel::Rans {
        return Vec::new();
    }
    let cfd = resolve_options(geom, cfd);
    let atm = aero.atmosphere.at(aero.reference_altitude);
    cfd.machs
        .iter()
        .map(|&m| {
            let bl = mesh::bl_params(&cfd, geom, &atm, m);
            (m, bl.first_height, bl.layers)
        })
        .collect()
}

/// The convective scheme of `cfd` as it is written in the configuration and in the records of a run.
fn scheme_name(cfd: &CfdOptions) -> String {
    format!("{:?}", cfd.scheme).to_lowercase()
}

/// The slope limiter in effect for `cfd` (the key, or the default of the model), as written in the records of a run; `None`
/// for `scheme = "jst"`.
fn effective_limiter_name(cfd: &CfdOptions) -> Option<String> {
    cfd.effective_limiter().map(|l| l.name().to_string())
}

/// How the CFD part of the table was made: solver, flow model, mesh and the cases by convergence status.
///
/// `size_factor` is the refinement factor of the mesh and `wall_size` the element size at the wall on that level. `stats`
/// are the statistics of the mesh the report describes (the one mesh of Euler, the largest-Mach mesh of RANS) and
/// `mach_meshes` the mesh of every Mach number of a RANS run (empty for Euler), all of which are recorded.
fn cfd_provenance(
    cfd: &CfdOptions,
    tools: &tools::ToolReport,
    stats: &mesh::MeshStats,
    mach_meshes: &[MachMesh],
    results: &[runner::CaseOutcome],
) -> aero::quality::CfdProvenance {
    let opts = serde_json::to_value(cfd).unwrap_or_default();
    let rans = cfd.model == FlowModel::Rans;
    aero::quality::CfdProvenance {
        solver: "SU2".into(),
        solver_version: tools.su2.version.clone(),
        model: format!("{:?}", cfd.model).to_lowercase(),
        turbulence_model: rans.then(|| "Spalart-Allmaras (SA-neg, FT2)".to_string()),
        scheme: Some(scheme_name(cfd)),
        limiter: effective_limiter_name(cfd),
        nondimensional: Some(cfd.is_nondimensional()),
        limiter_frozen: (cfd.model == FlowModel::Euler && cfd.effective_limiter().is_some()).then_some(!cfd.limiter_free_by_mesh),
        surface: opts.get("surface").and_then(|v| v.as_str()).unwrap_or("panel_mesh").to_string(),
        mesh: aero::quality::MeshProvenance {
            size_factor: Some(cfd.size_factor),
            wall_size: Some(cfd.level_wall_size()),
            cells: Some(stats.cells as u64),
            nodes: Some(stats.nodes as u64),
            per_mach: mach_meshes
                .iter()
                .map(|m| aero::quality::MachMeshProvenance {
                    mach: m.mach,
                    mesh_hash: m.mesh_hash.clone(),
                    cells: m.cells as u64,
                    nodes: m.nodes as u64,
                    tip_refinement: m.stats.tip_refinement.as_ref().map(|t| aero::quality::TipRefinementProvenance {
                        status: t.status.as_str().to_string(),
                        reason: t.reason.clone(),
                        size: t.size,
                    }),
                    wake_refinement: m.stats.wake_refinement.as_ref().map(|w| aero::quality::WakeRefinementProvenance {
                        status: w.status.as_str().to_string(),
                        reason: w.reason.clone(),
                        cap: w.cap,
                        h_ref: w.h_ref,
                    }),
                })
                .collect(),
        },
        cases: quality::run_case_counts(results),
        base: None,
    }
}

/// The model base drag of the faces the base marker holds at `mach` (power off, angle of attack 0): the base drag of the
/// component build-up, and the base drag of the fin trailing-edge faces that lie flush with the base plane. On the CAD B-rep and
/// the STL (`fin_edges_in_cfd`) those are the real trailing-edge faces ([`forces::fin_te_base_increment`]); on the rebuilt
/// geometry they are the blunted trailing-edge faces of the lens fins ([`forces::rebuilt_lens_edge_fraction`] of the fin
/// thickness wide), which the base marker holds when the rebuilt fin ends at the base plane at the root and at the tip (as
/// `mesh_gmsh.py` builds it). Both use the square trailing-edge base drag of the model ([`aero::AeroModel::fin_te_cd`]).
fn marker_model_base(model: &aero::AeroModel, geom: &Geometry, mach: f64, fin_edges_in_cfd: bool) -> f64 {
    let base = model.cd0(mach, false).base;
    if fin_edges_in_cfd {
        return base + forces::fin_te_base_increment(model, mach, true);
    }
    let tol = 1e-4 * geom.length;
    let flush = |f: &mesh::FinParams| (f.x_te - geom.length).abs() <= tol && (f.x_le + f.sweep + f.tip_chord - geom.length).abs() <= tol;
    match mesh::cad_description(geom).1.filter(flush) {
        Some(f) => base + model.fin_te_cd(mach, forces::rebuilt_lens_edge_fraction() * f.thickness),
        None => base,
    }
}

/// The record of the base drag of a RANS table ([`base_check`]): the label for `cfd_cause` (why the table takes the base from
/// CFD, [`base_cause`]; `None`: the model base), and per solved Mach number the CFD base force of the case at angle of attack 0
/// against the model base of the faces the base marker holds ([`marker_model_base`]) with the gates.
fn base_record(
    results: &[runner::CaseOutcome],
    meshes: &[MachMesh],
    model: &aero::AeroModel,
    geom: &Geometry,
    work: &Path,
    cfd_cause: Option<&str>,
    fin_edges_in_cfd: bool,
) -> aero::quality::BaseProvenance {
    let wake_of = |mach: f64| meshes.iter().find(|m| m.mach == mach).and_then(|m| m.stats.wake_refinement.clone());
    let facts = base_check::facts(results, &wake_of, work, geom.length, geom.base_radius, geom.boattail.is_some());
    let per_mach = facts
        .iter()
        .map(|f| base_check::crosscheck(f, marker_model_base(model, geom, f.mach, fin_edges_in_cfd), base_check::cfd_base_at(results, f.mach)))
        .collect();
    base_check::provenance(cfd_cause, per_mach)
}

/// The warning `IY-F550` when the Euler cases of `cfd` keep the slope limiter active because a mesh of `stats` has very flat
/// tetrahedra ([`mesh::limiter_free_warning`]); `None` for RANS (never frozen), for `scheme = "jst"` (no limiter) and for meshes
/// without them.
fn limiter_free_warning<'a>(cfd: &CfdOptions, stats: impl IntoIterator<Item = &'a mesh::MeshStats>) -> Option<String> {
    (cfd.model == FlowModel::Euler && cfd.scheme != Scheme::Jst).then(|| mesh::limiter_free_warning(stats)).flatten()
}

/// Builds the aerodynamic table with SU2: surface, mesh, case runner, table fill.
///
/// `raw` is the STL in metres, needed for `surface = "stl"` and `surface = "step"` (the registration reference).
#[allow(clippy::too_many_arguments)]
pub fn build_table_with_progress(
    geom: &Geometry,
    cfd: &CfdOptions,
    aero: &AeroOptions,
    out_dir: &Path,
    hash: String,
    extrapolation: Extrapolation,
    budget: &ResourceBudget,
    raw: Option<&[geom::stl::Triangle]>,
    progress: &(dyn Fn(CfdStage) + Sync),
) -> Result<(AeroTable, CfdReport)> {
    cfd.validate()?;
    let cfd = &resolve_options(geom, cfd);
    let tools = check_tools(cfd)?;
    let t0 = std::time::Instant::now();
    progress(CfdStage::Mesh);
    let atm = aero.atmosphere.at(aero.reference_altitude);
    let work = work_dir(cfd, out_dir);
    // RANS: one mesh per Mach number, made one after the other before the first case (gmsh and SU2 never run together);
    // Euler: one mesh for all of them.
    let (meshes, mut resolved) = ensure_mesh_any(cfd, geom, raw, &atm, &work, budget.threads, &mesh::mesh_machs(cfd))?;
    // Euler: a mesh with very flat tetrahedra keeps the slope limiter active in every case (a frozen limiter can diverge there).
    let limiter_warning = limiter_free_warning(&resolved, meshes.iter().map(|m| &m.stats));
    resolved.limiter_free_by_mesh = limiter_warning.is_some();
    let cfd = &resolved;
    // The mesh the report describes at top level: the only mesh, or the mesh of the largest Mach number.
    let mesh = meshes.last().expect("a run has a mesh");
    let mut quality: Vec<String> = meshes.iter().flat_map(|m| mesh::quality_warnings_at(&m.stats, m.mach)).collect();
    quality.extend(limiter_warning);
    for w in &quality {
        eprintln!("{}", coded_line("warning", "aero.cfd:", w));
    }
    let dims = ref_dims(geom);
    let sizes: Vec<(usize, usize)> = meshes.iter().map(|m| (m.stats.cells, m.stats.nodes)).collect();
    let plan = plan_resources_meshes(cfd, budget, &sizes, case::case_list(cfd).len());
    for n in &plan.notes {
        eprintln!("note: aero.cfd: {n}");
    }
    if let Some(why) = &plan.over_budget {
        bail!("{}", scoped("aero.cfd:", why));
    }
    let run = runner::RunSetup {
        opt: cfd,
        dims,
        atm,
        meshes: meshes.iter().map(|m| runner::MeshRef { mach: m.mach, hash: m.hash.clone(), file: m.su2.clone() }).collect(),
        work: work.clone(),
        ranks: plan.ranks,
        parallel: plan.parallel,
        tools: &tools,
    };
    let results = runner::run_all(&run, progress)?;
    progress(CfdStage::Table);
    let model = aero::AeroModel::new(geom.clone(), aero.clone());
    let first_error = |e: anyhow::Error| match results.iter().find_map(|r| r.error.as_ref().map(|m| (r.spec, m))) {
        Some((s, m)) => anyhow::anyhow!("{e}\nfirst failed case M={} alpha={} beta={} deg ({}): {m}", s.mach, s.alpha_deg, s.beta_deg, s.dir(&work).display()),
        None => e,
    };
    // The table takes the base term from CFD when `rans_base = "cfd"` or when any RANS case carries the base cap
    // in its axial coefficient (marker columns absent: the monitored total): the Barrowman base is then not added.
    // The choice is table-wide (all cases of a run come from one SU2 configuration, so the columns are all there or all absent).
    let markers = marker_columns(results.iter().filter_map(|r| r.result.as_ref()));
    let base_from_cfd = table_base_from_cfd(cfd.base_from_cfd(), markers != MarkerColumns::Present);
    let base_cfd = |r: &runner::CaseOutcome| !r.spec.is_roll();
    // Roll pairs (alpha = beta = 0, +-roll_rate_hat) per Mach number.
    let roll_pairs: Vec<general::RollPair> = if cfd.roll_damping {
        let mut machs: Vec<f64> = results.iter().filter(|r| r.spec.is_roll()).map(|r| r.spec.mach).collect();
        machs.dedup();
        machs
            .into_iter()
            .map(|m| {
                let c = |sign: f64| {
                    results
                        .iter()
                        .find(|r| r.spec.is_roll() && r.spec.mach == m && r.spec.roll_hat * sign > 0.0)
                        .and_then(|r| r.result.as_ref())
                        .and_then(|r| r.coeffs6)
                };
                general::RollPair { mach: m, roll_hat: cfd.roll_rate_hat, plus: c(1.0), minus: c(-1.0) }
            })
            .collect()
    } else {
        Vec::new()
    };
    let clp = general::roll_entries(&roll_pairs, &model);
    let shape = cfd.shape();
    let mut warnings: Vec<String> = Vec::new();
    for e in clp.iter().filter(|e| e.source != "cfd") {
        warnings.push(format!("[IY-F504] roll damping at M={}: using the Barrowman Clp ({:.3}): {}", e.mach, e.barrowman, e.reason.as_deref().unwrap_or("")));
    }
    let mut report = CfdReport {
        cases: results.len(),
        failed: results.iter().filter(|r| r.result.is_none()).map(|r| (r.spec.mach, r.spec.alpha_deg)).collect(),
        failed_cases: results.iter().filter(|r| r.result.is_none()).map(|r| r.spec.dir_name()).collect(),
        unconverged: unconverged_list(&results).map(|r| (r.spec.mach, r.spec.alpha_deg)).collect(),
        unconverged_cases: unconverged_list(&results).map(|r| r.spec.dir_name()).collect(),
        stalled_cases: results
            .iter()
            .filter_map(|r| r.result.as_ref().filter(|x| x.stalled).map(|x| StalledCase { case: r.spec.dir_name(), residual_drop: x.residual_drop }))
            .collect(),
        convergence: convergence::ConvergenceSummary::from_cases(results.iter().map(|r| (r.spec.dir_name(), r.convergence()))),
        wall_seconds: t0.elapsed().as_secs_f64(),
        scheme: Some(scheme_name(cfd)),
        limiter: effective_limiter_name(cfd),
        nondimensional: Some(cfd.is_nondimensional()),
        mesh_nodes: mesh.stats.nodes,
        mesh_cells: mesh.stats.cells,
        mesh_stats: Some(mesh.stats.clone()),
        mach_meshes: meshes
            .iter()
            .filter_map(|m| {
                Some(MachMesh {
                    mach: m.mach?,
                    mesh_hash: m.hash.clone(),
                    nodes: m.stats.nodes,
                    cells: m.stats.cells,
                    cached: m.cached,
                    stats: m.stats.clone(),
                })
            })
            .collect(),
        case_seconds: results.iter().filter_map(|r| r.result.as_ref().map(|x| x.wall_seconds)).sum(),
        alpha_mode: format!("{:?}", cfd.alpha_mode).to_lowercase(),
        ranks_per_case: plan.ranks,
        parallel_cases: plan.parallel,
        bytes_per_case: plan.bytes_per_case,
        est_wall_yplus: (cfd.model == FlowModel::Rans).then(|| mesh::wall_yplus(cfd, geom.length, &atm, mesh.mach.unwrap_or_default())),
        // Known before the table is built: the report of a run whose table cannot be built has it as well.
        table_kind: if cfd.general_table() { "general" } else { "axisymmetric" }.into(),
        shape_symmetry: format!("{shape:?}").to_lowercase(),
        domain: if cfd.symmetry { "half" } else { "full" }.into(),
        betas_deg: cfd.betas_deg.clone(),
        // The reference cant of the table (set again from the table below): a general table of the rebuilt geometry has none.
        fin_cant_ref_deg: if cfd.general_table() && !cfd.surface_is_user_shape() { 0.0 } else { geom.fins.as_ref().map_or(0.0, |f| f.cant_deg) },
        clp_source: if clp.is_empty() {
            "barrowman"
        } else if clp.iter().all(|e| e.source == "cfd") {
            "cfd"
        } else if clp.iter().all(|e| e.source != "cfd") {
            "barrowman"
        } else {
            "mixed"
        }
        .into(),
        clp: clp.clone(),
        base_treatment: cfd.base_treatment.filter(|_| cfd.model == FlowModel::Euler).map(|b| format!("{b:?}").to_lowercase()),
        warnings,
        ..Default::default()
    };
    report.warnings.extend(quality);
    report.warnings.extend(ran_on_warnings(&results));
    if let Some(info) = &mesh.stl {
        report.base_treatment = Some(info.base_treatment.clone());
        report.warnings.extend(info.warnings.clone());
        report.symmetry_check = serde_json::to_value(&info.symmetry).ok();
        report.fidelity = serde_json::to_value(serde_json::json!({
            "fidelity": info.fidelity,
            "union": info.union_report,
            "repair": info.repair,
        }))
        .ok();
    }
    if let Some(info) = &mesh.step {
        report.base_treatment = Some(info.base_treatment.clone());
        report.warnings.extend(info.warnings.clone());
        report.symmetry_check = serde_json::to_value(&info.symmetry).ok();
        report.step = serde_json::to_value(info).ok();
    }
    if cfd.model == FlowModel::Rans {
        let cause = base_cause(cfd.base_from_cfd(), markers);
        let base = base_record(&results, &report.mach_meshes, &model, geom, &work, cause, cfd.surface_is_user_shape());
        // The record decides: the CFD base by `rans_base = "cfd"` or by histories without the per-marker columns (the cause names
        // IY-F505 or IY-F506, whichever of the two warnings below the run gives).
        report.warnings.extend(base_check::cfd_base_warning(&base));
        report.base_crosscheck = Some(base);
        report.axial_breakdown = axial_breakdown(&results, &model, cfd.surface_is_user_shape());
        report.warnings.extend(marker_warnings(markers));
    }
    let results_raw = quality::raw_cases(&results);
    let records: (aero::quality::QualityMap, aero::quality::ComputedHull);
    let mut tab = if cfd.general_table() {
        let points: Vec<general::SolvedPoint6> = results
            .iter()
            .filter(|r| base_cfd(r))
            .map(|r| general::SolvedPoint6 {
                mach: r.spec.mach,
                alpha_deg: r.spec.alpha_deg,
                beta_deg: r.spec.beta_deg,
                coeffs: r.result.as_ref().and_then(|x| x.coeffs6),
            })
            .collect();
        // The rebuilt geometry has no fin cant, so its roll forcing is the model's: reference cant 0. The STL and the
        // STEP contain the cant of the real fins.
        let cant_ref = if cfd.surface_is_user_shape() { geom.fins.as_ref().map_or(0.0, |f| f.cant_deg) } else { 0.0 };
        let inp = general::GeneralInput {
            points: &points,
            roll: &roll_pairs,
            model: &model,
            flow: cfd.model,
            source_hash: hash,
            extrapolation,
            shape,
            average: cfd.alpha_mode == AlphaMode::Mirror,
            offset: cfd.alpha_mode == AlphaMode::Offset,
            mach_step: cfd.general_mach_step,
            fin_cant_ref_deg: cant_ref,
            fin_edges_in_cfd: cfd.surface_is_user_shape(),
            base_from_cfd,
        };
        // The record of the cases is written before the table is built: a run whose table cannot be built (every case at an
        // edge Mach number failed) leaves it as well.
        runner::write_cases_csv(&out_dir.join("cfd_cases.csv"), &results, &[], AlphaMode::Single)?;
        let (tab, fill) = match general::build_general(&inp) {
            Ok(built) => built,
            Err(e) => return Err(table_failure(first_error(e), &report)),
        };
        let usable: Vec<f64> = fill.slopes.iter().map(|s| s.mach).collect();
        let cols = quality::general_columns(&results_raw, &usable, shape);
        // The cases a node depends on, measured through the builder; the cases that failed are filled for it.
        let mt = general::model_table(&inp);
        let build = |p: &[general::SolvedPoint6]| general::build_general_with(&inp.with_points(p), Some(&mt)).ok().map(|r| r.0);
        let status = quality::general_status(&tab, &inp, &results_raw, &build);
        records = quality::general_map(&tab.meta.machs, &tab.meta.alphas_deg, &tab.meta.betas_deg, &cols, &status);
        report.axial = fill.axial.clone();
        report.filled = fill.filled.iter().map(|f| (f.0, f.1)).collect();
        report.cfd_region = Some(fill.region);
        report.model_outside_cfd_region = true;
        report.zero_angle = asymmetry::from_general(&points, &fill.slopes, shape, cfd.alpha_mode);
        report.diagnostics = fill.slopes;
        report.yaw_damping_from_pitch = fill.yaw_from_pitch;
        report.fin_cant_ref_deg = cant_ref;
        tab
    } else {
        let raw_points: Vec<table::SolvedPoint> = results
            .iter()
            .filter(|r| base_cfd(r))
            .map(|r| table::SolvedPoint { mach: r.spec.mach, alpha_deg: r.spec.alpha_deg, coeffs: r.result.as_ref().map(|x| x.coeffs) })
            .collect();
        let (points, asymmetry) = table::apply_alpha_mode(&raw_points, cfd.alpha_mode);
        // The record of the cases is written before the table is built (see above).
        runner::write_cases_csv(&out_dir.join("cfd_cases.csv"), &results, &points, cfd.alpha_mode)?;
        let (tab, mut fill) =
            match table::build_from_points_roll(&points, &model, cfd.model, hash, extrapolation, &clp, base_from_cfd, cfd.surface_is_user_shape()) {
                Ok(built) => built,
                Err(e) => return Err(table_failure(first_error(e), &report)),
            };
        let usable: Vec<f64> = fill.slopes.iter().map(|s| s.0).collect();
        let cols = quality::axisym_columns(&points, &usable);
        // The cases a node depends on, measured through the builder (the alpha mode included).
        let build = |p: &[table::SolvedPoint]| {
            let (p, _) = table::apply_alpha_mode(p, cfd.alpha_mode);
            table::build_from_points_roll(&p, &model, cfd.model, String::new(), extrapolation, &clp, base_from_cfd, cfd.surface_is_user_shape())
                .ok()
                .map(|r| r.0)
        };
        let parts = |mach: f64, alpha_rad: f64| quality::axial_parts(cfd.model, cfd.surface_is_user_shape(), base_from_cfd, &model, mach, alpha_rad);
        let status = quality::axisym_status(&tab, &raw_points, &results_raw, cfd.alpha_mode, &parts, &build);
        records = quality::axisym_map(&tab.meta.machs, &tab.meta.alphas_deg, &cols, &status);
        report.axial = std::mem::take(&mut fill.axial);
        report.filled = fill.filled;
        report.asymmetry = asymmetry;
        report.diagnostics =
            fill.slopes.iter().map(|&(mach, cna, xcp)| general::Slopes { mach, cna_pitch: cna, xcp_pitch: xcp, cna_yaw: None, xcp_yaw: None }).collect();
        report.zero_angle = asymmetry::from_axisymmetric(&report.asymmetry, &report.diagnostics, cfd.alpha_mode);
        report.fin_cant_ref_deg = tab.meta.fin_cant_ref_deg;
        tab
    };
    tab.meta.quality = Some(records.0);
    tab.meta.computed_hull = Some(records.1);
    let mut prov = cfd_provenance(cfd, &tools, &mesh.stats, &report.mach_meshes, &results);
    prov.base = report.base_crosscheck.clone();
    tab.meta.provenance = Some(aero::quality::Provenance { method: "cfd".into(), cfd: Some(prov), ..Default::default() });
    report.warnings.extend(asymmetry::warnings(
        &report.zero_angle,
        geom.fins.as_ref().map(|f| (cfd.level_wall_size(), f.thickness)),
        cfd.model == FlowModel::Rans,
    ));
    let solved_m = results.iter().filter(|r| r.result.is_some()).map(|r| r.spec.mach);
    let (lo, hi) = solved_m.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), m| (a.min(m), b.max(m)));
    if lo <= hi {
        let eps = 1e-9;
        report.mach_clamped_above = tab.meta.machs.last().is_some_and(|&m| m > hi + eps).then_some(hi);
        report.mach_clamped_below = tab.meta.machs.first().is_some_and(|&m| m < lo - eps).then_some(lo);
        if let Some(m) = report.mach_clamped_above {
            report.warnings.push(format!("[IY-F507] the table is held at its M = {m} values above M = {m} (no Mach extrapolation of the CFD data)"));
        }
        if let Some(m) = report.mach_clamped_below {
            report.warnings.push(format!("[IY-F507] the table is held at its M = {m} values below M = {m} (no Mach extrapolation of the CFD data)"));
        }
    }
    report.warnings.extend(stalled_warning(&report.stalled_cases));
    report.warnings.extend(convergence::not_converged_warning(&report.convergence));
    progress(CfdStage::Done);
    Ok((tab, report))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_euler_with_a_limiter_and_a_flat_mesh_gets_the_limiter_warning() {
        let flat = mesh::MeshStats {
            quality_counts: Some(size_bands::QualityCounts { tets: 6_931_574, sicn_below_0_01: 227, sicn_min: 0.0022, ..Default::default() }),
            ..Default::default()
        };
        let good = mesh::MeshStats {
            quality_counts: Some(size_bands::QualityCounts { tets: 3_500_000, sicn_below_0_01: 0, sicn_min: 0.05, ..Default::default() }),
            ..Default::default()
        };
        let euler = CfdOptions::default();
        assert!(limiter_free_warning(&euler, [&flat]).is_some_and(|w| w.contains("[IY-F550]") && w.contains("never frozen")));
        assert!(limiter_free_warning(&euler, [&good]).is_none());
        // One flat mesh among several is enough; RANS (never frozen) and JST (no limiter) get no warning.
        assert!(limiter_free_warning(&euler, [&good, &flat]).is_some());
        assert!(limiter_free_warning(&CfdOptions::rans(), [&flat]).is_none());
        assert!(limiter_free_warning(&CfdOptions { scheme: Scheme::Jst, ..Default::default() }, [&flat]).is_none());
    }
    use geom::sample::SampleRocket;
    use geom::{extract, ExtractOptions};

    fn opts(r: usize, p: usize) -> CfdOptions {
        CfdOptions { ranks_per_case: r, parallel_cases: p, ..Default::default() }
    }

    /// [`plan_resources_with`] without a detected memory limit (thread tests independent of the machine).
    fn plan(o: &CfdOptions, b: &ResourceBudget, cells: usize, n: usize) -> RunPlan {
        plan_resources_with(o, b, cells, 0, n, None)
    }

    #[test]
    fn the_record_of_a_run_counts_its_cases_by_the_status_they_give_their_nodes() {
        // What the table stage writes from the cases as the runner leaves them, through the same calls: the counts of the
        // provenance (`cfd_provenance`), the `unconverged` lists of the report (`unconverged_list`) and the cases of the quality
        // map (`quality::raw_cases`).
        use convergence::{Classification, Status};
        let case = |mach: f64, alpha: f64, roll_hat: f64, class: Status, flags: Option<(bool, bool, bool)>, rans: bool| {
            let class = Classification { status: class, ..Default::default() };
            let result = flags.map(|(converged, limit_cycle, stalled)| {
                let mut r: case::CaseResult = serde_json::from_value(serde_json::json!({
                    "input_hash": "h", "mach": mach, "alpha_deg": alpha, "coeffs": {"cn": 0.1, "ca": 0.3, "mom": 0.1}, "iterations": 500,
                    "converged": converged, "limit_cycle": limit_cycle, "stalled": stalled, "residual_first": -1.0, "residual_last": -8.0,
                    "wall_seconds": 1.0
                }))
                .unwrap();
                r.convergence = class.clone();
                r.reference_peak = rans.then_some(case::ResidualPeak { rho: -1.0, nu: -4.0 });
                r
            });
            let assessment = if result.is_none() { class } else { Classification::default() };
            runner::CaseOutcome {
                spec: case::CaseSpec { mach, alpha_deg: alpha, beta_deg: 0.0, roll_hat },
                result,
                error: None,
                cached: false,
                warm: false,
                assessment,
            }
        };
        let results = [
            // RANS: converged by both; accepted with a stalled residual, history classified converged (stalled); classified
            // unfinished with a stalled verdict (stalled).
            case(2.375, 0.0, 0.0, Status::Converged, Some((true, false, false)), true),
            case(2.375, -4.0, 0.0, Status::Converged, Some((false, true, true)), true),
            case(3.734, 4.0, 0.0, Status::Unfinished, Some((false, true, true)), true),
            // Euler: kept as practically converged (status accepted), history classified converged (converged); kept at the
            // iteration limit with a history classified unfinished (unfinished); a roll case kept as a limit cycle by its
            // classification (limit_cycle: counted, though no node depends on it); a failed case classified diverged.
            case(1.0, 4.0, 0.0, Status::Converged, Some((false, false, false)), false),
            case(1.0, 8.0, 0.0, Status::Unfinished, Some((false, false, false)), false),
            case(1.0, 0.0, 0.01, Status::LimitCycle, Some((false, false, false)), false),
            case(1.0, 12.0, 0.0, Status::Diverged, None, false),
        ];
        let tool = |name, v: Option<&str>| tools::ToolInfo { name, path: None, version: v.map(str::to_string), problem: None };
        let tools = tools::ToolReport {
            prefix: None,
            su2: tool("SU2_CFD", Some("8.3.0")),
            mpi: tool("mpirun", None),
            gmsh: tool("gmsh", None),
            manifold: tool("manifold3d", None),
        };
        let c = cfd_provenance(&CfdOptions::default(), &tools, &mesh::MeshStats::default(), &[], &results).cases;
        assert_eq!((c.total, c.failed, c.converged, c.unfinished, c.stalled, c.limit_cycle, c.diverged, c.unknown), (7, 1, 2, 1, 2, 1, 1, 0), "{c:?}");
        let listed: Vec<String> = unconverged_list(&results).map(|r| r.spec.dir_name()).collect();
        let want: Vec<String> = [1, 2, 4, 5].iter().map(|&i| results[i].spec.dir_name()).collect();
        assert_eq!(listed, want, "the cases with a result whose status is not converged, the roll case included");
        let raw = quality::raw_cases(&results);
        let statuses: Vec<aero::quality::Convergence> = raw.iter().map(|r| r.status).collect();
        use aero::quality::Convergence as C;
        assert_eq!(statuses, [C::Converged, C::Stalled, C::Stalled, C::Converged, C::Unfinished, C::Diverged], "the roll case is not a case of the map");
        assert_eq!(raw.iter().map(|r| r.has_result).collect::<Vec<_>>(), [true, true, true, true, true, false]);
    }

    #[test]
    fn provenance_names_the_solver_the_model_the_mesh_and_the_cases() {
        let tool = |name, v: Option<&str>| tools::ToolInfo { name, path: None, version: v.map(str::to_string), problem: None };
        let report = tools::ToolReport {
            prefix: None,
            su2: tool("SU2_CFD", Some("SU2 v8.3.0 \"Harrier\"")),
            mpi: tool("mpirun", None),
            gmsh: tool("gmsh", None),
            manifold: tool("manifold3d", None),
        };
        let stats = mesh::MeshStats { cells: 1_415_504, nodes: 302_867, ..Default::default() };
        let mut opt = CfdOptions { wall_size: 0.002, ..Default::default() };
        let p = cfd_provenance(&opt, &report, &stats, &[], &[]);
        assert_eq!((p.solver.as_str(), p.solver_version.as_deref()), ("SU2", Some("SU2 v8.3.0 \"Harrier\"")));
        assert_eq!((p.model.as_str(), p.turbulence_model.as_deref(), p.surface.as_str()), ("euler", None, "panel_mesh"));
        assert_eq!((p.mesh.wall_size, p.mesh.cells, p.mesh.nodes), (Some(0.002), Some(1_415_504), Some(302_867)));
        assert_eq!(p.mesh.size_factor, Some(1.0), "the default level is recorded, not left out");
        // On another level the record holds the factor and the wall size of that level.
        let fine = CfdOptions { wall_size: 0.002, size_factor: 0.5, ..Default::default() };
        let q = cfd_provenance(&fine, &report, &stats, &[], &[]);
        assert_eq!((q.mesh.size_factor, q.mesh.wall_size), (Some(0.5), Some(0.001)));
        assert_eq!(p.cases, aero::quality::CaseCounts::default());
        opt.model = FlowModel::Rans;
        opt.surface = config::SurfaceKind::Step;
        let p = cfd_provenance(&opt, &report, &stats, &[], &[]);
        assert_eq!((p.model.as_str(), p.surface.as_str()), ("rans", "step"));
        assert!(p.turbulence_model.as_deref().is_some_and(|m| m.starts_with("Spalart-Allmaras")));
        assert!(p.mesh.per_mach.is_empty(), "no per-Mach meshes were given");
        // A RANS run has one mesh per Mach number: every one is recorded (Mach, hash, cells, nodes), the largest-Mach mesh
        // stays in the single-mesh fields.
        let mm = |mach: f64, hash: &str, cells: usize, nodes: usize| MachMesh {
            mach,
            mesh_hash: hash.into(),
            cells,
            nodes,
            cached: false,
            stats: mesh::MeshStats { cells, nodes, ..Default::default() },
        };
        let meshes = [mm(1.832, "a1", 1_265_515, 533_985), mm(2.375, "b2", 1_310_510, 549_118), mm(3.147, "c3", 1_349_315, 562_900)];
        let p = cfd_provenance(&opt, &report, &mesh::MeshStats { cells: 1_349_315, nodes: 562_900, ..Default::default() }, &meshes, &[]);
        assert_eq!((p.mesh.cells, p.mesh.nodes), (Some(1_349_315), Some(562_900)));
        assert_eq!(p.mesh.per_mach.len(), 3);
        assert_eq!(
            (p.mesh.per_mach[1].mach, p.mesh.per_mach[1].mesh_hash.as_str(), p.mesh.per_mach[1].cells, p.mesh.per_mach[1].nodes),
            (2.375, "b2", 1_310_510, 549_118)
        );
        let json = serde_json::to_value(&p).unwrap();
        assert_eq!(json["mesh"]["per_mach"][2], serde_json::json!({"mach": 3.147, "mesh_hash": "c3", "cells": 1_349_315, "nodes": 562_900}));
        // The fin-tip edge refinement of each mesh, when the configuration asks for it: applied with its size, or the fallback
        // and its reason; a mesh without a record has no field.
        let tip = |status: tip_edges::TipStatus, reason: Option<&str>, size: Option<f64>| tip_edges::TipRecord {
            status,
            reason: reason.map(String::from),
            size,
            requested_size: Some(0.00014),
            ..Default::default()
        };
        let mut with_tips = meshes.clone();
        with_tips[0].stats.tip_refinement = Some(tip(tip_edges::TipStatus::Applied, None, Some(0.00014)));
        with_tips[1].stats.tip_refinement = Some(tip(tip_edges::TipStatus::Fallback, Some("gmsh crashed in all 4 attempts"), None));
        let p = cfd_provenance(&opt, &report, &mesh::MeshStats::default(), &with_tips, &[]);
        let json = serde_json::to_value(&p).unwrap();
        assert_eq!(json["mesh"]["per_mach"][0]["tip_refinement"], serde_json::json!({"status": "applied", "size": 0.00014}));
        assert_eq!(json["mesh"]["per_mach"][1]["tip_refinement"], serde_json::json!({"status": "fallback", "reason": "gmsh crashed in all 4 attempts"}));
        assert!(json["mesh"]["per_mach"][2].get("tip_refinement").is_none());
        // The near-wake box of each mesh, when the configuration asks for it; no field otherwise.
        let mut with_wake = meshes.clone();
        let b = wake_box::WakeBox { x0: 0.3, x1: 0.375, radius: 0.045, cap: 0.001421, grow: 0.2, h_ref: 0.002132 };
        with_wake[0].stats.wake_refinement = Some(wake_box::WakeRecord::applied(&b));
        with_wake[1].stats.wake_refinement = Some(wake_box::WakeRecord::not_applicable("no base plane"));
        let json = serde_json::to_value(cfd_provenance(&opt, &report, &mesh::MeshStats::default(), &with_wake, &[])).unwrap();
        assert_eq!(json["mesh"]["per_mach"][0]["wake_refinement"], serde_json::json!({"status": "applied", "cap": 0.001421, "h_ref": 0.002132}));
        assert_eq!(json["mesh"]["per_mach"][1]["wake_refinement"], serde_json::json!({"status": "not_applicable", "reason": "no base plane"}));
        assert!(json["mesh"]["per_mach"][2].get("wake_refinement").is_none() && json.get("base").is_none());
        // Euler: the record has no per-Mach list at all.
        let euler = cfd_provenance(&CfdOptions { wall_size: 0.002, ..Default::default() }, &report, &stats, &[], &[]);
        assert!(serde_json::to_value(&euler).unwrap()["mesh"].get("per_mach").is_none());
    }

    #[test]
    fn the_model_side_of_the_cross_check_holds_the_trailing_edge_faces_the_base_marker_holds() {
        let mut geom = extract(&SampleRocket::default().mesh(), &ExtractOptions::default()).unwrap();
        let base_only = |g: &Geometry, mach: f64| aero::AeroModel::new(g.clone(), AeroOptions::default()).cd0(mach, false).base;
        // Fins ending ahead of the base: the base drag alone, on every surface.
        let f = geom.fins.clone().unwrap();
        geom.fins = Some(geom::FinSet { x_le_root: geom.length - f.root_chord - 0.05, ..f.clone() });
        let model = aero::AeroModel::new(geom.clone(), AeroOptions::default());
        for user_shape in [false, true] {
            assert_eq!(marker_model_base(&model, &geom, 2.0, user_shape), base_only(&geom, 2.0));
        }
        // Fins flush with the base at the root and the tip.
        geom.fins = Some(geom::FinSet { x_le_root: geom.length - f.root_chord, sweep: f.root_chord - f.tip_chord, ..f.clone() });
        let model = aero::AeroModel::new(geom.clone(), AeroOptions::default());
        let fl = geom.fins.as_ref().unwrap();
        // The CAD B-rep and the STL: the real trailing-edge faces (the term the table adds with the model base).
        let step = marker_model_base(&model, &geom, 2.0, true);
        assert!((step - base_only(&geom, 2.0) - forces::fin_te_base_increment(&model, 2.0, true)).abs() < 1e-15);
        // The rebuilt geometry: the blunted trailing-edge faces of the lens fins, 4 e (1 - e) of the thickness wide.
        let cad = marker_model_base(&model, &geom, 2.0, false);
        let want = aero::model::base_cd(2.0) * fl.count as f64 * fl.span * forces::rebuilt_lens_edge_fraction() * fl.thickness / geom.ref_area;
        assert!(want > 0.0 && (cad - base_only(&geom, 2.0) - want).abs() < 1e-15, "{cad} {want}");
        // A tip trailing edge ahead of the base: the rebuilt trailing-edge face is slanted and lies in the wall marker.
        geom.fins = Some(geom::FinSet { sweep: f.root_chord - f.tip_chord - 0.01, ..fl.clone() });
        let model = aero::AeroModel::new(geom.clone(), AeroOptions::default());
        assert_eq!(marker_model_base(&model, &geom, 2.0, false), base_only(&geom, 2.0));
        // A root trailing edge ahead of the base with the tip trailing edge at the base: slanted as well, no term.
        let l = geom.length;
        geom.fins = Some(geom::FinSet { x_le_root: l - f.root_chord - 0.05, sweep: f.root_chord + 0.05 - f.tip_chord, ..f.clone() });
        let model = aero::AeroModel::new(geom.clone(), AeroOptions::default());
        let g = geom.fins.as_ref().unwrap();
        assert!((g.x_le_root + g.sweep + g.tip_chord - l).abs() < 1e-12);
        assert_eq!(marker_model_base(&model, &geom, 2.0, false), base_only(&geom, 2.0));
        // A root trailing edge within 0.5 % of the base: the rebuilt fin ends at the base plane (as the mesher builds it), so
        // with the tip at the base the blunted face is in the base marker and the term is there.
        let x_le = 0.997 * l - f.root_chord;
        geom.fins = Some(geom::FinSet { x_le_root: x_le, sweep: l - f.tip_chord - x_le, ..f.clone() });
        let model = aero::AeroModel::new(geom.clone(), AeroOptions::default());
        let g = geom.fins.as_ref().unwrap();
        let want = aero::model::base_cd(2.0) * g.count as f64 * g.span * forces::rebuilt_lens_edge_fraction() * g.thickness / geom.ref_area;
        assert!((marker_model_base(&model, &geom, 2.0, false) - base_only(&geom, 2.0) - want).abs() < 1e-15);
    }

    #[test]
    fn the_cause_of_a_cfd_base_is_the_configuration_first_then_the_missing_marker_columns() {
        use MarkerColumns::{Absent, Partial, Present};
        for cfd in [false, true] {
            for markers in [Present, Partial, Absent] {
                let cause = base_cause(cfd, markers);
                assert_eq!(cause.is_some(), table_base_from_cfd(cfd, markers != Present), "{cfd} {markers:?}");
                let want = match (cfd, markers) {
                    (true, _) => Some(base_check::CAUSE_CONFIGURED),
                    (false, Partial) => Some(base_check::CAUSE_MARKERS_MISSING),
                    (false, Absent) => Some(base_check::CAUSE_MARKERS_ABSENT),
                    (false, Present) => None,
                };
                assert_eq!(cause, want, "{cfd} {markers:?}");
            }
        }
    }

    #[test]
    fn the_cfd_base_warning_names_the_marker_warning_the_run_gives() {
        use MarkerColumns::{Absent, Partial, Present};
        let result = |missing: bool| {
            let mut r: case::CaseResult = serde_json::from_value(serde_json::json!({
                "input_hash": "h", "mach": 2.0, "alpha_deg": 0.0, "coeffs": {"cn": 0.0, "ca": 0.3, "mom": 0.0}, "iterations": 500,
                "converged": true, "residual_first": -1.0, "residual_last": -8.0, "wall_seconds": 1.0
            }))
            .unwrap();
            r.axial = Some(if missing {
                case::AxialRecord { wall_cfx: None, base_cfx: None, base_in_cfx: true, markers_missing: true }
            } else {
                case::AxialRecord { wall_cfx: Some(0.2), base_cfx: Some(0.1), base_in_cfx: false, markers_missing: false }
            });
            r
        };
        let (with, without) = (result(false), result(true));
        assert_eq!(marker_columns([&with, &with].into_iter()), Present);
        assert_eq!(marker_columns([&with, &without].into_iter()), Partial);
        assert_eq!(marker_columns([&without, &without].into_iter()), Absent);
        assert_eq!(marker_columns(std::iter::empty()), Present, "no axial record (Euler): nothing is missing");
        assert!(!rans_markers_missing([&with].into_iter()) && rans_markers_missing([&with, &without].into_iter()));
        // Every history without the columns: only IY-F506 is given, and the IY-F548 of the CFD base names it (with rans_base =
        // "model"); some without them: IY-F505 and IY-F506, and IY-F548 names IY-F505, whose remedy applies.
        for (markers, given, named) in [(Absent, vec!["[IY-F506]"], "IY-F506"), (Partial, vec!["[IY-F505]", "[IY-F506]"], "IY-F505")] {
            let codes: Vec<String> = marker_warnings(markers).iter().map(|w| w[..9].to_string()).collect();
            assert_eq!(codes, given, "{markers:?}");
            let w = base_check::cfd_base_warning(&base_check::provenance(base_cause(false, markers), vec![])).unwrap();
            assert!(w.starts_with("[IY-F548] ") && w.contains(named) && !w.contains("rans_base = \"cfd\")"), "{markers:?}: {w}");
            let other = if named == "IY-F505" { "IY-F506" } else { "IY-F505" };
            assert!(!w.contains(other), "{markers:?}: {w}");
        }
        assert!(marker_warnings(Present).is_empty() && base_cause(false, Present).is_none());
    }

    #[test]
    fn a_rans_table_records_the_cfd_base_against_the_model_base_with_or_without_the_wake_box() {
        let geom = extract(&SampleRocket::default().mesh(), &ExtractOptions::default()).unwrap();
        let model = aero::AeroModel::new(geom.clone(), AeroOptions::default());
        let work = test_tmp::TempDir::new("base_record");
        let result = |mach: f64, alpha: f64, status: convergence::Status, base: Option<f64>| {
            let mut r: case::CaseResult = serde_json::from_value(serde_json::json!({
                "input_hash": "h", "mach": mach, "alpha_deg": alpha, "coeffs": {"cn": 0.1, "ca": 0.3, "mom": 0.1},
                "iterations": 500, "converged": status == convergence::Status::Converged, "residual_first": -1.0, "residual_last": -8.0,
                "wall_seconds": 1.0, "reference_peak": {"rho": -1.0, "nu": -4.0}, "stalled": status == convergence::Status::Stalled,
                "limit_cycle": status == convergence::Status::Stalled
            }))
            .unwrap();
            r.convergence = convergence::Classification { status, ..Default::default() };
            r.axial = base.map(|b| case::AxialRecord { wall_cfx: Some(0.2), base_cfx: Some(b), base_in_cfx: false, markers_missing: false });
            r
        };
        let outcome = |spec: case::CaseSpec, r: Option<case::CaseResult>| runner::CaseOutcome {
            spec,
            result: r,
            error: None,
            cached: false,
            warm: false,
            assessment: Default::default(),
        };
        let results = vec![
            outcome(case::CaseSpec::new(2.0, 0.0), Some(result(2.0, 0.0, convergence::Status::Converged, Some(0.1)))),
            outcome(case::CaseSpec::new(2.0, 4.0), Some(result(2.0, 4.0, convergence::Status::Stalled, Some(0.1)))),
            outcome(case::CaseSpec::new(3.0, 0.0), Some(result(3.0, 0.0, convergence::Status::Stalled, None))),
            outcome(case::CaseSpec::roll(3.0, 0.01), Some(result(3.0, 0.0, convergence::Status::Converged, Some(0.5)))),
        ];
        // The surface file of the case at M 2: a half disk of the base radius at the base plane with Cp = -0.18.
        let (l, rb) = (geom.length, geom.base_radius);
        let n = 16;
        let mut pts = vec![[l, 0.0, 0.0]];
        pts.extend((0..n).map(|k| {
            let t = std::f64::consts::PI * k as f64 / (n - 1) as f64;
            [l, rb * t.sin(), rb * t.cos()]
        }));
        let mut vtk = format!("# vtk DataFile Version 3.0\nvtk output\nASCII\nDATASET UNSTRUCTURED_GRID\nPOINTS {} double\n", pts.len());
        vtk += &pts.iter().map(|p| format!("{} {} {}", p[0], p[1], p[2])).collect::<Vec<_>>().join("\n");
        vtk += &format!("\nCELLS {} {}\n", n - 1, 4 * (n - 1));
        vtk += &(1..n).map(|k| format!("3 0 {k} {}", k + 1)).collect::<Vec<_>>().join("\n");
        vtk += &format!(
            "\nCELL_TYPES {}\n{}\nPOINT_DATA {}\nSCALARS Pressure_Coefficient double 1\nLOOKUP_TABLE default\n",
            n - 1,
            "5\n".repeat(n - 1),
            pts.len()
        );
        vtk += &"-0.18 ".repeat(pts.len());
        let dir = case::CaseSpec::new(2.0, 0.0).dir(&work);
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("surface_flow.vtk"), vtk).unwrap();
        let mm = |mach: f64, wake: Option<wake_box::WakeRecord>| MachMesh {
            mach,
            mesh_hash: String::new(),
            nodes: 0,
            cells: 0,
            cached: false,
            stats: mesh::MeshStats { wake_refinement: wake, ..Default::default() },
        };
        let b = wake_box::WakeBox { x0: l, x1: l + 0.1, radius: 0.1, cap: 0.004, grow: 0.2, h_ref: 0.006 };
        // Without the option (no record of the box): the model base with the CFD base as the cross-check value.
        let plain = [mm(2.0, None), mm(3.0, None)];
        let r = base_record(&results, &plain, &model, &geom, &work, None, false);
        assert_eq!((r.source.as_str(), r.label.as_str()), ("model", aero::quality::BASE_LABEL_MODEL));
        assert_eq!(r.per_mach.iter().map(|m| m.mach).collect::<Vec<_>>(), [2.0, 3.0], "the roll case is no Mach number of its own");
        let m2 = &r.per_mach[0];
        let want = model.cd0(2.0, false).base;
        assert!((m2.model_base.unwrap() - want).abs() < 1e-12 && m2.cfd_base == Some(0.1));
        assert!((m2.relative_difference.unwrap() - (0.1 / want - 1.0)).abs() < 1e-12);
        assert!((m2.disk_cp.unwrap() - 0.18).abs() < 1e-12 && m2.wake_refinement == "not_requested");
        let v = |m: &aero::quality::BaseCrossCheck| m.gates.iter().map(|g| format!("{} {}", g.name, g.verdict)).collect::<Vec<_>>();
        // The case at 4 deg is stalled, but only angle of attack 0 counts; the disk |Cp| 0.18 lies in the band at M 2.
        assert_eq!(v(m2)[..3], ["converged pass", "wake_refined fail", "love_band pass"]);
        let m3 = &r.per_mach[1];
        assert!(m3.cfd_base.is_none() && m3.relative_difference.is_none());
        assert_eq!(v(m3)[..3], ["converged fail", "wake_refined fail", "love_band not_evaluated"]);
        // With the box on the mesh of M 2 and the CFD base as the base drag of the table.
        let boxed = [mm(2.0, Some(wake_box::WakeRecord::applied(&b))), mm(3.0, Some(wake_box::WakeRecord::not_applicable("x")))];
        let r = base_record(&results, &boxed, &model, &geom, &work, Some(base_check::CAUSE_CONFIGURED), false);
        assert_eq!((r.source.as_str(), r.label.as_str()), ("cfd", aero::quality::BASE_LABEL_CFD));
        assert_eq!((r.per_mach[0].wake_refinement.as_str(), r.per_mach[1].wake_refinement.as_str()), ("applied", "not_applicable"));
        assert_eq!(v(&r.per_mach[0])[1], "wake_refined pass");
        let w = base_check::cfd_base_warning(&r).unwrap();
        assert!(w.contains("M 3: converged fails, wake_refined fails, love_band not evaluated") && !w.contains("M 2:"), "{w}");
    }

    #[test]
    fn provenance_records_the_scheme_and_the_limiter_in_effect() {
        let report = tools::ToolReport {
            prefix: None,
            su2: tools::ToolInfo { name: "SU2_CFD", path: None, version: None, problem: None },
            mpi: tools::ToolInfo { name: "mpirun", path: None, version: None, problem: None },
            gmsh: tools::ToolInfo { name: "gmsh", path: None, version: None, problem: None },
            manifold: tools::ToolInfo { name: "manifold3d", path: None, version: None, problem: None },
        };
        let stats = mesh::MeshStats::default();
        let rec = |o: CfdOptions| {
            let p = cfd_provenance(&o, &report, &stats, &[], &[]);
            (p.scheme.clone(), p.limiter.clone(), serde_json::to_value(&p).unwrap())
        };
        let name = |s: &Option<String>| s.as_deref().map(str::to_string);
        // Euler: Roe and Venkatakrishnan, whatever the key says.
        let (scheme, limiter, _) = rec(CfdOptions::default());
        assert_eq!((name(&scheme), name(&limiter)), (Some("roe".into()), Some("venkatakrishnan".into())));
        // RANS: the default is the node-based Venkatakrishnan limiter; the limiter in effect is recorded, set or not.
        let (scheme, limiter, _) = rec(CfdOptions::rans());
        assert_eq!((name(&scheme), name(&limiter)), (Some("roe".into()), Some("venkatakrishnan".into())));
        let (scheme, limiter, json) = rec(CfdOptions { limiter: Some(config::Limiter::VanAlbadaEdge), ..CfdOptions::rans() });
        assert_eq!((name(&scheme), name(&limiter)), (Some("roe".into()), Some("van_albada_edge".into())));
        assert_eq!((json["scheme"].as_str(), json["limiter"].as_str()), (Some("roe"), Some("van_albada_edge")));
        let (scheme, limiter, _) = rec(CfdOptions { scheme: Scheme::Hllc, ..CfdOptions::rans() });
        assert_eq!((name(&scheme), name(&limiter)), (Some("hllc".into()), Some("venkatakrishnan".into())));
        // JST has no limiter: the field is not written.
        let (scheme, limiter, json) = rec(CfdOptions { scheme: Scheme::Jst, ..CfdOptions::rans() });
        assert_eq!((name(&scheme), limiter), (Some("jst".into()), None));
        assert!(json.get("limiter").is_none(), "{json}");
    }

    #[test]
    fn provenance_records_the_formulation_the_cases_were_solved_in() {
        let report = tools::ToolReport {
            prefix: None,
            su2: tools::ToolInfo { name: "SU2_CFD", path: None, version: None, problem: None },
            mpi: tools::ToolInfo { name: "mpirun", path: None, version: None, problem: None },
            gmsh: tools::ToolInfo { name: "gmsh", path: None, version: None, problem: None },
            manifold: tools::ToolInfo { name: "manifold3d", path: None, version: None, problem: None },
        };
        let stats = mesh::MeshStats::default();
        let rec = |o: CfdOptions| serde_json::to_value(cfd_provenance(&o, &report, &stats, &[], &[])).unwrap();
        // SI units are recorded as such (a record without the field says nothing): Euler, `scheme = "jst"` and an explicit
        // `false`. The RANS default, with the key left out, is the non-dimensional formulation, and so is an explicit `true`.
        assert_eq!(rec(CfdOptions::default())["nondimensional"], serde_json::json!(false));
        assert_eq!(rec(CfdOptions { scheme: Scheme::Jst, ..CfdOptions::rans() })["nondimensional"], serde_json::json!(false));
        let si = rec(CfdOptions { nondimensional: Some(false), ..CfdOptions::rans() });
        assert_eq!(si["nondimensional"], serde_json::json!(false));
        let default = rec(CfdOptions::rans());
        assert_eq!(default["nondimensional"], serde_json::json!(true));
        let on = rec(CfdOptions { nondimensional: Some(true), ..CfdOptions::rans() });
        assert_eq!(on["nondimensional"], serde_json::json!(true));
        // The scheme and the limiter are recorded beside it, unchanged by the formulation.
        assert_eq!((on["scheme"].as_str(), on["limiter"].as_str()), (si["scheme"].as_str(), si["limiter"].as_str()));
        assert_eq!((default["scheme"].as_str(), default["limiter"].as_str()), (Some("roe"), Some("venkatakrishnan")));
    }

    #[test]
    fn the_report_names_the_scheme_limiter_and_formulation_in_effect() {
        let named = |o: &CfdOptions| (scheme_name(o), effective_limiter_name(o), o.is_nondimensional());
        assert_eq!(named(&CfdOptions::default()), ("roe".into(), Some("venkatakrishnan".into()), false));
        assert_eq!(named(&CfdOptions::rans()), ("roe".into(), Some("venkatakrishnan".into()), true));
        let old = CfdOptions { limiter: Some(config::Limiter::VanAlbadaEdge), nondimensional: Some(false), ..CfdOptions::rans() };
        assert_eq!(named(&old), ("roe".into(), Some("van_albada_edge".into()), false));
        assert_eq!(named(&CfdOptions { scheme: Scheme::Jst, ..CfdOptions::rans() }), ("jst".into(), None, false));
        // The report writes them, and leaves out a limiter that does not exist.
        let report = |o: &CfdOptions| {
            let r = CfdReport {
                scheme: Some(scheme_name(o)),
                limiter: effective_limiter_name(o),
                nondimensional: Some(o.is_nondimensional()),
                ..Default::default()
            };
            serde_json::to_value(r).unwrap()
        };
        let j = report(&CfdOptions::rans());
        assert_eq!((j["scheme"].as_str(), j["limiter"].as_str(), j["nondimensional"].as_bool()), (Some("roe"), Some("venkatakrishnan"), Some(true)));
        let j = report(&CfdOptions { scheme: Scheme::Jst, ..CfdOptions::rans() });
        assert!(j.get("limiter").is_none() && j["nondimensional"] == serde_json::json!(false), "{j}");
        // A report that does not say (the other callers build one by hand) writes none of the three.
        let j = serde_json::to_value(CfdReport::default()).unwrap();
        assert!(j.get("scheme").is_none() && j.get("limiter").is_none() && j.get("nondimensional").is_none(), "{j}");
    }

    #[test]
    fn resource_plan_caps_threads_and_resolves_auto() {
        let b = |t, m| ResourceBudget { threads: t, memory_bytes: m };
        let p = plan(&opts(4, 4), &b(20, None), 100_000, 12);
        assert_eq!((p.ranks, p.parallel), (4, 4));
        assert!(p.notes.is_empty() && p.memory.is_none() && p.over_budget.is_none());
        // parallel is reduced first, then ranks
        let p = plan(&opts(4, 4), &b(10, None), 100_000, 12);
        assert_eq!((p.ranks, p.parallel), (4, 2));
        let p = plan(&opts(4, 4), &b(3, None), 100_000, 12);
        assert_eq!((p.ranks, p.parallel), (3, 1));
        // auto
        let p = plan(&opts(0, 0), &b(20, None), 100_000, 12);
        assert_eq!((p.ranks, p.parallel), (4, 5));
        let p = plan(&opts(0, 0), &b(2, None), 100_000, 12);
        assert_eq!((p.ranks, p.parallel), (2, 1));
        let p = plan(&opts(2, 0), &b(8, None), 100_000, 3);
        assert_eq!((p.ranks, p.parallel), (2, 3), "never more than the number of cases");
    }

    #[test]
    fn resource_plan_respects_memory() {
        let b = ResourceBudget { threads: 20, memory_bytes: Some(2_000_000_000) };
        // 1 M cells, 4 ranks: about 3.5 GB per case -> one case, refused.
        let p = plan_resources(&opts(4, 4), &b, 1_000_000, 12);
        assert_eq!(p.parallel, 1);
        let why = p.over_budget.as_deref().expect("over budget");
        assert!(why.starts_with("[IY-F002] a single CFD case needs about 3.5 GB (Euler on 1000000 cells") && why.contains("4 ranks"), "{why}");
        assert!(
            why.contains("memory budget of 2.0 GB (resources.memory_gb)") && why.contains("larger wall_size") && why.contains("raise resources.memory_gb"),
            "{why}"
        );
        // 100 k cells: about 0.49 GB per case -> 4 fit into 2.2 GB.
        let p = plan_resources(&opts(4, 8), &ResourceBudget { threads: 40, memory_bytes: Some(2_200_000_000) }, 100_000, 12);
        assert_eq!(p.parallel, 4, "{p:?}");
        assert!(p.over_budget.is_none() && p.notes.iter().any(|n| n.contains("parallel_cases reduced from 8 to 4 (memory budget 2.2 GB")), "{p:?}");
        assert!(case_memory_bytes(FlowModel::Rans, 100_000, 4) >= case_memory_bytes(FlowModel::Euler, 100_000, 4));
    }

    #[test]
    fn a_run_of_several_meshes_is_planned_for_the_one_that_needs_the_most_memory() {
        let rans = CfdOptions { ranks_per_case: 4, parallel_cases: 4, ..CfdOptions::rans() };
        let b = ResourceBudget { threads: 16, memory_bytes: Some(40_000_000_000) };
        // The meshes of the Basic Finner RANS run at M 1.832, 2.375, 2.718, 3.147 (cells, nodes).
        let meshes = [(1_265_515, 533_985), (1_310_510, 549_118), (1_306_150, 555_691), (1_349_315, 562_900)];
        let p = plan_resources_meshes(&rans, &b, &meshes, 20);
        assert_eq!(p.bytes_per_case, case_memory_bytes_mesh(FlowModel::Rans, 1_349_315, 562_900, 4));
        for &(c, n) in &meshes {
            assert!(p.bytes_per_case >= case_memory_bytes_mesh(FlowModel::Rans, c, n, 4));
        }
        // More cells do not mean more nodes (M 2.375 against M 2.718), and the RANS estimate is per node: the mesh with
        // fewer cells and more nodes decides.
        let q = plan_resources_meshes(&rans, &b, &meshes[1..3], 20);
        assert_eq!(q.bytes_per_case, case_memory_bytes_mesh(FlowModel::Rans, 1_306_150, 555_691, 4));
        // Order does not matter, one mesh gives the plan of that mesh, and an Euler run (one mesh) is unchanged.
        let rev: Vec<(usize, usize)> = meshes.iter().rev().copied().collect();
        assert_eq!(plan_resources_meshes(&rans, &b, &rev, 20), p);
        assert_eq!(plan_resources_meshes(&rans, &b, &meshes[..1], 20), plan_resources_mesh(&rans, &b, 1_265_515, 533_985, 20));
        let euler = CfdOptions { ranks_per_case: 4, parallel_cases: 4, ..Default::default() };
        assert_eq!(plan_resources_meshes(&euler, &b, &[(100_000, 20_000)], 12), plan_resources_mesh(&euler, &b, 100_000, 20_000, 12));
        // The budget check is against that mesh: a budget that holds the smaller meshes only refuses the run.
        let tight = ResourceBudget { memory_bytes: Some(p.bytes_per_case - 1), ..b };
        assert!(plan_resources_meshes(&rans, &tight, &meshes, 20).over_budget.is_some());
        assert!(plan_resources_meshes(&rans, &tight, &meshes[..1], 20).over_budget.is_none());
    }

    #[test]
    fn the_report_lists_the_meshes_of_a_rans_run_and_an_euler_report_is_unchanged() {
        let none = serde_json::to_value(CfdReport::default()).unwrap();
        assert!(none.get("mach_meshes").is_none(), "Euler reports have no per-Mach list");
        let stats = mesh::MeshStats { nodes: 7, cells: 9, bl_layers: 42, bl_first_height: 5.26e-7, ..Default::default() };
        let report =
            CfdReport { mach_meshes: vec![MachMesh { mach: 1.832, mesh_hash: "h".into(), nodes: 7, cells: 9, cached: true, stats }], ..Default::default() };
        let v = serde_json::to_value(&report).unwrap();
        let m = &v["mach_meshes"][0];
        assert!(m["mach"] == 1.832 && m["mesh_hash"] == "h" && m["cells"] == 9 && m["cached"] == true, "{m}");
        assert!(m["stats"]["bl_layers"] == 42 && m["stats"]["bl_first_height"] == 5.26e-7, "{m}");
    }

    #[test]
    fn the_first_heights_of_a_rans_run_are_listed_without_meshing() {
        let g = extract(&SampleRocket::default().mesh(), &ExtractOptions::default()).unwrap();
        let aero = AeroOptions::default();
        let atm = aero.atmosphere.at(aero.reference_altitude);
        let o = CfdOptions { machs: vec![1.077, 1.832, 4.3], ..CfdOptions::rans() };
        let list = rans_first_heights(&g, &o, &aero);
        assert_eq!(list.len(), 3);
        for (&(m, h, layers), &mach) in list.iter().zip(&o.machs) {
            let bl = mesh::bl_params(&resolve_options(&g, &o), &g, &atm, mach);
            assert_eq!((m, h, layers), (mach, bl.first_height, bl.layers));
        }
        assert!(list[0].1 > list[1].1 && list[1].1 > list[2].1, "the first layer is thinner at the higher Mach number: {list:?}");
        // The list does not depend on the other Mach numbers.
        let alone = rans_first_heights(&g, &CfdOptions { machs: vec![1.832], ..o.clone() }, &aero);
        assert_eq!(alone[0], list[1]);
        assert!(rans_first_heights(&g, &CfdOptions::default(), &aero).is_empty());
        // The lines under the reference mesh of `cfd-check --mesh`: only for a run of several Mach numbers.
        let notes = rans_mesh_notes(&[(1.077, 8.48e-7, 40), (1.832, 5.26e-7, 42), (4.3, 2.44e-7, 45)], 4.3);
        assert_eq!(notes.len(), 4);
        assert!(notes[0].contains("one mesh per Mach number") && notes[0].contains("M = 4.3, the largest"), "{notes:?}");
        assert_eq!(notes[2], "    M = 1.832: first height 5.26e-7 m, 42 prism layers");
        assert!(rans_mesh_notes(&[(1.832, 5.26e-7, 42)], 1.832).is_empty() && rans_mesh_notes(&[], 1.0).is_empty());
    }

    #[test]
    fn a_failed_mesh_of_a_rans_run_names_its_mach_number() {
        let g = extract(&SampleRocket::default().mesh(), &ExtractOptions::default()).unwrap();
        let atm = AeroOptions::default().atmosphere.at(0.0);
        let dir = test_tmp::TempDir::new("mesh_error_mach");
        // A fin layout that is not symmetric about y = 0 is refused before gmsh runs, so the test needs no tools.
        let rans = CfdOptions { symmetry: false, fin_roll_deg: 10.0, machs: vec![0.8, 2.0], ..CfdOptions::rans() };
        let e = ensure_mesh_any(&rans, &g, None, &atm, &dir, 1, &mesh::mesh_machs(&rans)).unwrap_err().to_string();
        assert!(e.starts_with("[IY-F012] RANS mesh of M = 0.8: aero.cfd: the RANS boundary-layer mesh needs a fin layout symmetric"), "{e}");
        // The Mach number of the failed mesh, not of the run: the first mesh that fails is named.
        let e = ensure_mesh_any(&rans, &g, None, &atm, &dir, 1, &[2.0]).unwrap_err().to_string();
        assert!(e.starts_with("[IY-F012] RANS mesh of M = 2: "), "{e}");
    }

    #[test]
    fn a_table_that_cannot_be_built_leaves_the_report_of_the_run_in_its_error() {
        let report = CfdReport {
            cases: 4,
            failed: vec![(2.0, 0.0)],
            failed_cases: vec!["m2.000_a00.00".into()],
            table_kind: "axisymmetric".into(),
            ..Default::default()
        };
        let e = table_failure(anyhow::anyhow!("[IY-F004] all CFD cases at the lowest Mach number (2) failed\nfirst failed case"), &report);
        // The message is the one of the error; the report comes along for the caller that writes `cfd_report.json`.
        assert_eq!(format!("{e:#}"), "[IY-F004] all CFD cases at the lowest Mach number (2) failed\nfirst failed case");
        let f = e.downcast_ref::<TableFailure>().expect("the error carries the report");
        assert_eq!((f.report.cases, f.report.failed.len(), f.report.table_kind.as_str()), (4, 1, "axisymmetric"));
        assert_eq!(f.report.failed_cases, ["m2.000_a00.00"]);
    }

    #[test]
    fn stalled_cases_are_named_with_their_residual_drop() {
        assert_eq!(stalled_warning(&[]), None);
        let w = stalled_warning(&[StalledCase { case: "m2.000_a00.00".into(), residual_drop: Some(0.94) }]).unwrap();
        assert!(w.starts_with("[IY-F508] 1 RANS case accepted with a stalled residual, not converged"), "{w}");
        assert!(w.contains("needs only 0.5 orders below the reference, convergence 3") && w.contains("m2.000_a00.00 (0.9 orders below the reference)"), "{w}");
    }

    #[test]
    fn the_cases_that_ran_past_their_stop_decision_are_counted_and_named_for_the_report() {
        let result = |decided: usize, ended: usize, warn: bool| case::CaseResult {
            input_hash: "h".into(),
            mach: 2.0,
            alpha_deg: 0.0,
            coeffs: forces::BodyCoeffs { cn: 0.0, ca: 0.3, mom: 0.0 },
            coeffs6: None,
            beta_deg: 0.0,
            roll_hat: 0.0,
            iterations: ended,
            converged: true,
            residual_first: None,
            residual_last: None,
            wall_seconds: 1.0,
            reference_peak: None,
            limit_cycle: false,
            stalled: false,
            residual_drop: None,
            yplus_p95: None,
            axial: None,
            warnings: if warn { vec!["[IY-F530] stopped at iteration 120 by the stop rule".into()] } else { vec![] },
            limiter_frozen_at: None,
            convergence: convergence::Classification { rows_judged: decided, ..Default::default() },
        };
        let outcome = |alpha: f64, r: Option<case::CaseResult>| runner::CaseOutcome {
            spec: case::CaseSpec::new(2.0, alpha),
            result: r,
            error: None,
            cached: false,
            warm: false,
            assessment: Default::default(),
        };
        // No case ran on: nothing to report (a failed case and a case that stopped as decided are not listed).
        assert!(ran_on_warnings(&[outcome(0.0, Some(result(120, 122, false))), outcome(4.0, None)]).is_empty());
        // Two of three ran on: one line with the count and the extra iterations, then one line per case.
        let w = ran_on_warnings(&[
            outcome(0.0, Some(result(120, 3000, true))),
            outcome(4.0, Some(result(100, 101, false))),
            outcome(8.0, Some(result(90, 400, true))),
        ]);
        assert_eq!(w.len(), 3, "{w:?}");
        assert!(w[0].starts_with("[IY-F530] 2 of 3 cases ran past their stop decision") && w[0].contains("3190 iterations more than decided"), "{}", w[0]);
        assert_eq!(w[1], "[IY-F530] case m2.000_a00.00: decided at iteration 120, ran to iteration 3000");
        assert_eq!(w[2], "[IY-F530] case m2.000_a08.00: decided at iteration 90, ran to iteration 400");
    }

    #[test]
    fn resource_plan_defaults_to_the_available_memory() {
        // The default budget (resources.memory_gb = 0) is the memory available to the process: the default RANS
        // setup (4 ranks x 4 cases, 735 k nodes at 5 mm: about 9 GB per case) on a machine with 30 GB available runs
        // 3 cases at a time instead of 4.
        let rans = CfdOptions { ranks_per_case: 4, parallel_cases: 4, ..CfdOptions::rans() };
        let avail = |gb: f64| Some(panel::memory::Available { bytes: (gb * 1e9) as u64, source: "available memory, MemAvailable in /proc/meminfo".into() });
        let b = ResourceBudget { threads: 16, memory_bytes: None };
        let p = plan_resources_with(&rans, &b, 1_000_000, 735_366, 20, avail(30.0));
        assert!((p.bytes_per_case as f64 / 1e9 - 8.98).abs() < 0.05, "{p:?}");
        assert_eq!(p.parallel, 3, "{p:?}");
        assert_eq!(p.memory.as_ref().map(|m| m.1.as_str()), Some("available memory, MemAvailable in /proc/meminfo"));
        assert!(p.notes.iter().any(|n| n.contains("memory budget 30.0 GB from available memory")), "{p:?}");
        // Less than one case: refused, with the estimate and what to change.
        let p = plan_resources_with(&rans, &b, 1_000_000, 735_366, 20, avail(8.0));
        let why = p.over_budget.expect("over budget");
        assert!(why.contains("about 9.0 GB (RANS on 1000000 cells / 735366 nodes, 4 ranks)") && why.contains("RANS default 0.005 m"), "{why}");
        assert!(why.contains("set resources.memory_gb") && why.contains("MemAvailable"), "{why}");
        // An explicit budget overrides the detected memory.
        let p = plan_resources_with(&rans, &ResourceBudget { memory_bytes: Some(40_000_000_000), ..b }, 1_000_000, 735_366, 20, avail(8.0));
        assert!(p.over_budget.is_none() && p.parallel == 4 && p.memory.as_ref().unwrap().1 == "resources.memory_gb", "{p:?}");
        // Nothing known (other systems): no memory check.
        let p = plan_resources_with(&rans, &b, 1_000_000, 735_366, 20, None);
        assert!(p.memory.is_none() && p.over_budget.is_none() && p.parallel == 4);
        // plan_resources_mesh detects the memory itself when no budget is set.
        let p = plan_resources_mesh(&rans, &b, 1_000_000, 735_366, 20);
        assert_eq!(p.memory.is_some(), panel::memory::available().is_some());
    }

    #[test]
    fn automatic_options_are_resolved_from_the_layout() {
        let g = extract(&SampleRocket::default().mesh(), &ExtractOptions::default()).unwrap();
        let d = resolve_options(&g, &CfdOptions::default());
        // Default configuration: half model, axisymmetric table, quarter mesh (unchanged behaviour).
        assert!(d.symmetry && d.z_mirror_mesh && d.shape() == ShapeSymmetry::Axisymmetric && !d.general_table());
        // Sideslip, roll cases or symmetry = false need the full domain.
        for o in [
            CfdOptions { betas_deg: vec![0.0, 4.0], ..Default::default() },
            CfdOptions { roll_damping: true, ..Default::default() },
            CfdOptions { symmetry: false, ..Default::default() },
        ] {
            let r = resolve_options(&g, &o);
            assert!(!r.symmetry && r.z_mirror_mesh, "{r:?}");
        }
        // The RANS boundary-layer mesh is not z-symmetric: the -alpha cases are solved.
        let r = resolve_options(&g, &CfdOptions { model: FlowModel::Rans, ..Default::default() });
        assert!(r.symmetry && !r.z_mirror_mesh, "{r:?}");
        // The fin layout decides the shape symmetry when sideslip is solved.
        let r = resolve_options(&g, &CfdOptions { betas_deg: vec![0.0, 4.0], fin_roll_deg: 10.0, ..Default::default() });
        assert_eq!((r.shape(), r.z_mirror_mesh, r.symmetry), (ShapeSymmetry::None, false, false));
        let three = extract(&SampleRocket { fin_count: 3, ..Default::default() }.mesh(), &ExtractOptions::default()).unwrap();
        let r = resolve_options(&three, &CfdOptions { betas_deg: vec![0.0, 4.0], ..Default::default() });
        assert_eq!((r.shape(), r.z_mirror_mesh), (ShapeSymmetry::PitchPlane, false));
        // An explicit choice wins; an STL surface keeps its options until the united surface has been checked
        // (see `symmetry`), and `shape()` is `none` until then.
        let r = resolve_options(&g, &CfdOptions { surface: SurfaceKind::Stl, ..Default::default() });
        assert_eq!((r.shape(), r.symmetry, r.z_mirror_mesh), (ShapeSymmetry::None, true, true));
        let r = resolve_options(&g, &CfdOptions { shape_symmetry: Some(ShapeSymmetry::PitchPlane), ..Default::default() });
        assert_eq!(r.shape(), ShapeSymmetry::PitchPlane);
    }

    #[test]
    fn missing_tools_give_clear_error() {
        let g = extract(&SampleRocket::default().mesh(), &ExtractOptions::default()).unwrap();
        let o = CfdOptions { su2: "no_such_su2_cfd".into(), ..Default::default() };
        let e = build_table_with_progress(
            &g,
            &o,
            &AeroOptions::default(),
            Path::new("."),
            "h".into(),
            Extrapolation::Linear,
            &ResourceBudget::default(),
            None,
            &|_| {},
        )
        .err()
        .unwrap()
        .to_string();
        assert!(e.starts_with("[IY-F001] SU2 is not installed (install with `install.sh --cfd`"), "{e}");
        assert!(e.contains("no_such_su2_cfd"));
    }

    #[test]
    fn memory_estimate_per_node_for_rans() {
        // Euler: 40 MB per rank + 3.3 kB per cell, unchanged.
        assert_eq!(case_memory_bytes(FlowModel::Euler, 100_000, 4), (4.0 * 40e6 + 3.3e3 * 100_000.0) as u64);
        // RANS of a tetrahedral mesh without a node count (5.5 cells per node): not below the Euler figure.
        let tet = case_memory_bytes(FlowModel::Rans, 550_000, 4) as f64;
        assert!((tet - (4.0 * 40e6 + (RANS_BYTES_PER_NODE * 100_000.0).max(3.3e3 * 550_000.0))).abs() < 1e5);
        // A prism boundary-layer mesh (one node per cell, here 100 k cells and 100 k nodes) is sized by its nodes.
        let prism = case_memory_bytes_mesh(FlowModel::Rans, 100_000, 100_000, 4);
        assert!(prism > case_memory_bytes_mesh(FlowModel::Rans, 100_000, 0, 4));
        assert_eq!(prism, (4.0 * 40e6 + RANS_BYTES_PER_NODE * 100_000.0) as u64);
        // The node count does not change the Euler estimate.
        assert_eq!(case_memory_bytes_mesh(FlowModel::Euler, 100_000, 7, 4), case_memory_bytes(FlowModel::Euler, 100_000, 4));
        assert_eq!(estimate_nodes(550_000), 100_000);
    }

    #[test]
    fn rans_report_axial_breakdown_serde_default() {
        let r: forces::AxialReportEntry = serde_json::from_str("{}").unwrap();
        assert_eq!(r, forces::AxialReportEntry::default());
        assert!(serde_json::to_value(CfdReport::default()).unwrap()["axial_breakdown"].as_array().unwrap().is_empty());
    }

    /// Every `IY-Fnnn` code of the sources is documented in `doc/source/errors/cfd.rst` and the other way round, and
    /// every error of the embedded scripts carries one.
    #[test]
    fn coded_lines_lead_with_the_code() {
        assert_eq!(scoped("aero.cfd:", "[IY-F002] a single case"), "[IY-F002] aero.cfd: a single case");
        assert_eq!(scoped("aero.cfd:", "[IY-C510] aero.cfd: ranks"), "[IY-C510] aero.cfd: ranks");
        assert_eq!(
            coded_line("warning", "aero.cfd: case m0.5_a00.00:", "[IY-F523] wall y+ not checked"),
            "warning[IY-F523]: aero.cfd: case m0.5_a00.00: wall y+ not checked"
        );
        assert_eq!(coded_line("warning", "aero.cfd:", "[IY-C511] aero.cfd: model"), "warning[IY-C511]: aero.cfd: model");
        assert_eq!(coded_line("error", "aero.cfd: case x failed:", "plain"), "error: aero.cfd: case x failed: plain");
    }

    #[test]
    fn error_codes_are_documented_and_scripts_are_coded() {
        fn codes(text: &str, out: &mut std::collections::BTreeSet<String>) {
            for (i, _) in text.match_indices("IY-F") {
                let d = &text[i + 4..];
                if d.len() >= 3 && d.as_bytes()[..3].iter().all(u8::is_ascii_digit) {
                    out.insert(format!("IY-F{}", &d[..3]));
                }
            }
        }
        let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
        let (mut in_src, mut in_doc) = (std::collections::BTreeSet::new(), std::collections::BTreeSet::new());
        for e in std::fs::read_dir(&src).unwrap() {
            let p = e.unwrap().path();
            if p.file_name().is_some_and(|n| n == "config.rs") {
                continue;
            }
            let text = std::fs::read_to_string(&p).unwrap();
            if p.extension().is_some_and(|x| x == "py") {
                for (i, _) in text.match_indices("mesh error: ").chain(text.match_indices("union error: ")) {
                    assert!(text[..i].ends_with("] "), "{}: error without a code at byte {i}", p.display());
                }
            }
            codes(&text.replace("IY-F{", ""), &mut in_src);
        }
        let doc = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../doc/source/errors/cfd.rst");
        codes(&std::fs::read_to_string(&doc).expect("doc/source/errors/cfd.rst"), &mut in_doc);
        assert_eq!(in_src, in_doc, "codes differ between the sources and doc/source/errors/cfd.rst");
    }
}
