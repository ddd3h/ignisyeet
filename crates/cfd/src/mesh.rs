// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Volume meshing with gmsh (python API), driven by an embedded script.
//!
//! # Method
//!
//! * **Geometry** (`surface = "panel_mesh"`): the extracted geometry (body profile and fin set) is
//!   rebuilt as an OpenCASCADE solid inside gmsh: the profile (simplified to 0.05 mm) is revolved,
//!   the fins (biconvex section, constant thickness, taper and sweep exactly as in the `panel`
//!   mesh) are lofted and **fused** with the body by a boolean union. The result is a proper union
//!   with exact curves, which gmsh remeshes with its own surface mesher (size `wall_size`, finer on
//!   curved edges). A fin points to `+z` (see [`crate::surface`]).
//! * Why not the panel triangulation: its triangles are extremely small at the nose tip and where
//!   the pointed fin meets the body, and gmsh's discrete-surface tetrahedralisation fails on them
//!   ("vertex lies in a segment"). The CAD route is robust and also provides curvature-based refinement.
//! * Farfield: a sphere of radius `farfield L` centred at mid-body (`farfield` marker).
//! * Half model (`symmetry`): the ball is cut at `y = 0` with an OCC boolean (`symmetry` marker is the
//!   resulting plane face, with the body section as a hole). The body-of-revolution seam is placed away
//!   from `y = 0`.
//! * Volume (Euler): tetrahedra (HXT) with a size field `min(farfield L / 10, wall_size + 0.2 d)` of the
//!   distance `d` to the wall, i.e. growth about 1.2 per element row. The SU2 mesh is written by gmsh with the
//!   physical groups `wall`, `base`, `farfield`, `symmetry`.
//! * Fin faces (`fin_size`, [`CfdOptions::fin_size_for`]; Euler default a quarter of the fin thickness): a second
//!   threshold field of the distance to the fin faces gives `fin_size` there, graded by the same growth (the minimum of
//!   both fields; the smallest size is then at most `fin_size`). A fin face is a wall face whose centre of mass lies
//!   outside the body profile by more than a tenth of the span. With `fin_size = wall_size` (RANS default) the size field
//!   is the wall field alone.
//! * Volume (RANS, [`BlParams`]): prismatic boundary layer on wall and base, built by the script from the surface mesh
//!   of the half solid `y >= 0` (same size field as Euler). Columns along node normals: the most visible direction of
//!   the incident wall triangles, in the plane on `y = 0`, smoothed where that keeps them visible and fanned out of
//!   concave corners (the fin-body junction) like a fillet. Layer law ([`bl_layers`]): first height from
//!   [`first_height`] for `yplus` at 5 % of the body length and the Mach number of the mesh, growth ratio
//!   [`BL_GROWTH`] until the last layer is [`BL_TOP`] `wall_size` (about the height of the tetrahedra outside, so the
//!   size changes smoothly at the layer top), with fewer layers where that would be thicker than [`BL_DELTA_FACTOR`]
//!   turbulent boundary layer thicknesses at the body end (same Mach number) or [`BL_RADIUS_FRACTION`] of the body radius (the tetrahedra
//!   then start from the last layer height and grow by 1.2 per row up to `wall_size`); 22 mm at wall_size 2.5 mm, 25 mm
//!   (half the body radius) from 3 mm on for the sample rocket. Base columns are at most [`BL_BASE_FRACTION`] of the
//!   base radius: behind the base they only resolve the reverse flow of the wake. Near the junction the columns are
//!   thinner (at most [`BL_JUNCTION`] of the thickness plus the distance to the junction), so are columns that diverge
//!   from their neighbours round fin edges and tips (the layer top widens by at most [`BL_FAN`] `wall_size`), and
//!   columns whose prisms would invert are thinned locally (the layer count stays; a thinner column grows more slowly).
//!   The fin edges are blunted (the section thickness of `xi` in `[edge_blunt, 1 - edge_blunt]` stretched over the
//!   chord, about 8 % of the thickness at the edges). Outside, gmsh meshes the `y = 0` plane around the layer section
//!   and a box farfield (half width `farfield L`), and fills the volume with tetrahedra of size `wall_size` at the layer
//!   top growing by 1.2 per element row. The mesh (tetrahedra, prisms; marker triangles and the quadrilateral layer
//!   faces on `y = 0`) is written by `su2_writer.py`, which orients the cells by their signed volume and rejects
//!   inverted prisms, cells of non-positive volume and boundary faces without a marker; an invalid layer is meshed again
//!   once with more smoothing and a thinner junction, then it is a mesh error. The full domain is the half mirrored
//!   about `y = 0`; `z_mirror_mesh` has no effect, and a fin layout that is not symmetric about `y = 0` is rejected. The
//!   SICN quality covers the tetrahedra only.
//!
//! The mesh is cached below `<workdir>/mesh/` keyed by a hash of the geometry and the settings. A RANS mesh is made
//! for one Mach number, from the geometry, the mesh options and that Mach number only (the layer height follows its
//! freestream, [`bl_params`]), and cached below `<workdir>/mesh-M<mach>/` ([`mesh_slot`]): a run of several Mach numbers
//! holds one mesh per Mach number, and the mesh of a Mach number does not depend on the others in the run. Euler has no
//! such rule and keeps one mesh for all Mach numbers.
//!
//! # Domain, markers and the z-mirrored mesh
//!
//! Farfield and domain by wall surface and symmetry: `panel_mesh` half model = half ball (`y >= 0`, `symmetry` on
//! `y = 0`); `panel_mesh` full domain with a layout symmetric about `y = 0` = the half ball mirrored about `y = 0`
//! (a full ball in one piece fails in HXT at the periodic seam; the `symmetry` marker is dropped); an asymmetric
//! layout (three fins) = a box of side `2 farfield L` whose six faces share their edges (otherwise HXT reports a
//! vertex on a segment). `stl` and `step` (Euler) mesh a quarter or half of a ball or box when the surface checks
//! symmetric about `z = 0` and `y = 0` and mirror it; RANS meshes half a box and mirrors it for the full domain, or
//! meshes a closed wall in a full box (`step`, asymmetric shape). Markers: `wall` (monitored surface), `base` (not
//! monitored in Euler), `farfield` (characteristic non-reflecting), `symmetry` (`y = 0`, half domain only; also the
//! quadrilateral layer sides in RANS), `symz` (`z = 0`, only while a quarter domain is meshed, dropped on mirroring).
//! The `wall`/`base` split of a triangle uses its centroid and normal: `base` when the centroid lies behind the base
//! plane `x = L` by more than `1e-4 L`, or inside that tolerance with the normal along `+x` (flat base and a fin
//! trailing edge flush with the base).
//!
//! `z_mirror_mesh`: only the quarter `y >= 0, z >= 0` is meshed and mirrored about `z = 0` (cell vertex order
//! swapped to keep the orientation, nodes on `z = 0` shared), which makes the half-model mesh exactly symmetric in
//! `z`: `-alpha` is the mirror image of `+alpha`, the `alpha = 0` normal force vanishes and `alpha_mode = "mirror"`
//! needs no `-alpha` runs. It is ignored for shapes that are not symmetric in `z` and in RANS.
//!
//! # Tail fairing and meshing threads
//!
//! The inviscid flow behind a flat base has no well-posed steady solution (an asymmetric wake), so Euler appends a
//! cone of length `tail_fairing x` base radius (closed on a flat face at 10 % of the base radius). Its faces are
//! `base`, not monitored; the Barrowman base term replaces the base drag. The mesh is generated on one thread: with
//! several threads the mesh differs from run to run and the CFD result is not reproducible. The sample rocket at
//! 2 mm / 1 mm fin faces has about 1.4 M half-model cells (0.23 M `wall`, 15 k `base`, 33 k `symmetry` triangles), 0.94 M
//! with the fin faces at 2 mm too.
//! Mesh quality: the invalid-layer retry uses 10 smoothing passes and a junction factor of 0.25; the attempt
//! that passed is stored in `mesh_stats.json` (`bl_attempt`), with the layer-top size ratios `bl_top_ratio_p99` and
//! `bl_top_ratio_max`.
//!
//! # Files below `<workdir>/mesh/` (RANS: `<workdir>/mesh-M<mach>/`, one directory per Mach number)
//!
//! `mesh.su2`, `params.json` (the settings the mesh was made with), `mesh.log` and `mesh_stats.json`: `nodes`, `cells`,
//! `by_type`, `quality_sicn_min`, `quality_sicn_mean`, `cells_sicn_below_0.05` (tetrahedra only for a RANS mesh),
//! `wall_triangles`, `seconds_setup`, `seconds_mesh`; a RANS mesh adds `bl_layers`, `bl_first_height` (m),
//! `bl_thickness` (m) (thickest column), `bl_invalid` (invalid prisms in the written mesh; an invalid layer is a mesh
//! error, so always 0), `bl_attempt` (1 or 2: the build that passed the check) and `bl_top_ratio_p99` /
//! `bl_top_ratio_max` (ratio of the tetrahedron height at the layer top to the last layer height, larger over smaller).
//! The statistics also carry `size_factor` (the refinement level, [`LevelSizes`]) and `size_bands` (cell count and cell
//! length by distance from the wall, [`crate::size_bands`]); both are added after the mesher has finished, from the mesh file.
//!
//! # Refinement level
//!
//! `aero.cfd.size_factor` takes every target length of the mesh to one level in [`LevelSizes`] (and, for the prism layer,
//! in [`bl_params`]); the mesher scripts read the resulting values from `params.json` as before, so a factor of 1 gives
//! the parameters, the mesh hash and the mesh of an unscaled configuration. The far field, the geometry (profile
//! tolerance, tail fairing, fin edge blunting) and the thresholds on the geometry are not scaled.

use crate::case::hash_parts;
use crate::config::{y_symmetric_layout, CfdOptions, FlowModel};
use crate::size_bands::{QualityCounts, SizeBand};
use crate::tools;
use aero::atmosphere::Atmosphere;
use anyhow::{bail, Context, Result};
use geom::Geometry;
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

pub const SCRIPT: &str = include_str!("mesh_gmsh.py");
/// SU2 writer of the boundary-layer mesh (imported by [`SCRIPT`]).
pub const WRITER: &str = include_str!("su2_writer.py");
/// Prismatic boundary layer for the half or full domain (imported by [`SCRIPT`] and `mesh_step.py`).
pub const BL_LAYER: &str = include_str!("bl_layer.py");

/// Growth of the element size away from the wall per element row (the slope 0.2 of `h(s) = wall_size + 0.2 s`).
pub const BASE_GROWTH: f64 = 1.2;
/// Elements per circle of the curvature refinement of the rebuilt geometry and the CAD B-rep (the STL surface uses
/// [`STL_CURVATURE_ELEMENTS`]).
pub const CURVATURE_ELEMENTS: usize = 24;
/// `Mesh.MeshSizeMin` of the rebuilt geometry and the STL surface in wall sizes: `wall_size / MIN_SIZE_DIVISOR`.
pub const MIN_SIZE_DIVISOR: f64 = 8.0;
/// Curvature refinement and smallest size of the STL surface: coarser than the CAD mesh, because curvature-driven sizes
/// below the wall size make the remeshed discrete surface contain inverted facets that HXT rejects on some STLs (the 24
/// elements per circle and `wall_size / 8` of the CAD mesh failed on the sample STL with a few 1e-7 m of coordinate noise).
pub const STL_CURVATURE_ELEMENTS: usize = 12;
pub const STL_MIN_SIZE_DIVISOR: f64 = 5.0;

/// Number of curvature elements per circle on the level `factor` (`aero.cfd.size_factor`): the unscaled count divided by
/// the factor and rounded (gmsh takes a whole number).
pub fn scaled_curvature_elements(base: usize, factor: f64) -> usize {
    if factor == 1.0 {
        base
    } else {
        ((base as f64 / factor).round() as usize).max(1)
    }
}

/// The target lengths of the mesh of one refinement level: the unscaled values (`wall_size`, `fin_size`, the far-field
/// size `farfield radius / 10`, the growth `0.2` of the size away from the wall, the curvature count) taken to the
/// level of `aero.cfd.size_factor` in one place, so that every length of the mesh scales by the same factor and the
/// size field `h(s) = size_factor (wall_size + 0.2 s)` of the whole domain is geometrically similar to the unscaled
/// one. The far-field radius, the geometry and the thresholds that decide whether the geometry is acceptable are not
/// scaled (they keep using the options as given).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LevelSizes {
    pub size_factor: f64,
    /// Surface element size of the wall \[m\].
    pub wall_size: f64,
    /// Surface element size on the fin faces \[m\] ([`CfdOptions::fin_size_for`] of the unscaled options, scaled).
    pub fin_size: f64,
    /// Largest element size \[m\], reached in the far field.
    pub max_size: f64,
    /// Growth of the size per element row away from the wall: `1 + 0.2 size_factor`.
    pub growth: f64,
    pub curvature_elements: usize,
}

impl LevelSizes {
    /// `fin_thickness`: thickness of the fins (`None` without fins), `farfield_radius`: radius \[m\] (the largest size is
    /// a tenth of it), `base_curvature`: elements per circle of the unscaled mesh.
    pub fn new(opt: &CfdOptions, fin_thickness: Option<f64>, farfield_radius: f64, base_curvature: usize) -> Self {
        Self {
            size_factor: opt.size_factor,
            wall_size: opt.level_wall_size(),
            fin_size: opt.level_fin_size(fin_thickness),
            max_size: opt.level_length(farfield_radius / 10.0),
            growth: 1.0 + opt.level_length(BASE_GROWTH - 1.0),
            curvature_elements: scaled_curvature_elements(base_curvature, opt.size_factor),
        }
    }
}

/// Growth ratio of the prism layer heights.
pub const BL_GROWTH: f64 = 1.2;
/// Height of the last prism layer in wall sizes (about the height of the tetrahedra at the layer top).
pub const BL_TOP: f64 = 1.3;
/// Column thickness at the fin-body junction in layer thicknesses (it grows with the distance to the junction).
pub const BL_JUNCTION: f64 = 0.5;
/// Cap of the layer thickness: this multiple of the turbulent flat-plate boundary layer thickness `0.37 L Re_L^-0.2`
/// at the body end and the Mach number of the mesh.
pub const BL_DELTA_FACTOR: f64 = 1.5;
/// Cap of the layer thickness in largest body radii.
pub const BL_RADIUS_FRACTION: f64 = 0.5;
/// Cap of the columns on the flat base in base radii: behind the base the layers only resolve the reverse flow of the
/// wake next to the wall.
pub const BL_BASE_FRACTION: f64 = 0.25;
/// Largest widening of the layer top where neighbouring columns diverge (round fin edges and tips), in wall sizes.
pub const BL_FAN: f64 = 2.0;
/// Attempts of the prism layer, the second after the first failed the validity check: normal smoothing passes and
/// junction thickness ([`BL_JUNCTION`]).
pub const BL_ATTEMPTS: [(usize, f64); 2] = [(3, BL_JUNCTION), (10, 0.25)];
/// Fin edge bluntness: the biconvex section is cut at this fraction of the chord from each edge.
pub const BL_EDGE_BLUNT: f64 = 0.02;
/// The first layer height gives `yplus` at this fraction of the body length (behind the nose tip).
pub const BL_YPLUS_STATION: f64 = 0.05;

/// Flat-plate estimate of the wall distance of the first cell centre that gives `yplus`.
///
/// Turbulent flat plate `Cf = 0.0576 Re_L^(-1/5)` at the body length and the freestream of `atm` at
/// `mach`: `u_tau = U sqrt(Cf / 2)`, `y = yplus nu / u_tau`.
pub fn first_height(yplus: f64, length: f64, atm: &Atmosphere, mach: f64) -> f64 {
    let u = mach * atm.sound_speed;
    let re = u * length / atm.kinematic_viscosity();
    let cf = 0.0576 * re.powf(-0.2);
    yplus * atm.kinematic_viscosity() / (u * (0.5 * cf).sqrt())
}

/// Estimated y+ of the first prism layer (RANS): the first layer height of [`bl_params`] (chosen for `yplus` x
/// `size_factor` at [`BL_YPLUS_STATION`] of the body length) over the flat-plate height of y+ = 1 at the body length,
/// at the Mach number `mach` (see [`first_height`]). The ratio of the two heights does not depend on the Mach number
/// (both scale with the friction velocity of the same flat plate), so every Mach number of a run has the same estimate.
pub fn wall_yplus(opt: &CfdOptions, length: f64, atm: &Atmosphere, mach: f64) -> f64 {
    first_height(opt.level_yplus(), BL_YPLUS_STATION * length, atm, mach) / first_height(1.0, length, atm, mach)
}

/// Prism boundary layer (RANS), `bl` in `params.json`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BlParams {
    /// First layer height \[m\].
    pub first_height: f64,
    pub layers: usize,
    /// Geometric growth ratio of the layer heights.
    pub ratio: f64,
    /// Total thickness \[m\].
    pub thickness: f64,
    /// Fin edge bluntness (fraction of the chord, see [`BL_EDGE_BLUNT`]).
    pub edge_blunt: f64,
    /// Normal smoothing passes.
    pub smoothing: usize,
    /// Smoothing passes of the normals near the junction (they fan out of the corner).
    pub corner_smoothing: usize,
    /// Column thickness at the junction in layer thicknesses (see [`BL_JUNCTION`]).
    pub junction: f64,
    /// Largest widening of the layer top over diverging columns, in wall sizes ([`BL_FAN`]).
    pub fan: f64,
    /// Thickness cap of the columns on the base \[m\] ([`BL_BASE_FRACTION`]).
    pub base_thickness: f64,
    /// Size of the tetrahedra at the layer top \[m\]: the smaller of `wall_size` and the last layer height; they grow
    /// by 1.2 per element row from there.
    pub top_size: f64,
    /// Parameters of the next attempt after an invalid layer (`None` = mesh error).
    pub retry: Option<Box<BlParams>>,
}

/// Layer count and total thickness of a prism layer of first height `h1` growing by `ratio` until the last layer is at
/// least `top` high (one layer if `h1` already is).
pub fn bl_layers(h1: f64, top: f64, ratio: f64) -> (usize, f64) {
    let n = if h1 >= top || ratio <= 1.0 { 1 } else { ((top / h1).ln() / ratio.ln() - 1e-9).ceil() as usize + 1 };
    let t = if ratio == 1.0 { h1 * n as f64 } else { h1 * (ratio.powi(n as i32) - 1.0) / (ratio - 1.0) };
    (n, t)
}

/// Growth ratio `r` (1 to 2) of `n` layers of first height `h1` that add up to `thickness` (1 when `n` layers of `h1` are
/// already as thick).
fn layer_ratio(h1: f64, n: usize, thickness: f64) -> f64 {
    if thickness <= n as f64 * h1 {
        return 1.0;
    }
    let (mut lo, mut hi) = (1.0f64, 2.0f64);
    for _ in 0..100 {
        let r = 0.5 * (lo + hi);
        if h1 * (r.powi(n as i32) - 1.0) / (r - 1.0) > thickness {
            hi = r;
        } else {
            lo = r;
        }
    }
    0.5 * (lo + hi)
}

/// The prism layer of the level `factor` of a layer of first height `h1` and `thickness`: first height `factor h1`,
/// growth ratio `BL_GROWTH^factor`, the same total thickness, the number of layers that follows from them and the
/// growth ratio that makes exactly that many add up to the thickness. Returns (first height, layers, ratio).
fn scaled_layer(h1: f64, thickness: f64, factor: f64) -> (f64, usize, f64) {
    let h = h1 * factor;
    let g = BL_GROWTH.powf(factor);
    let n = (((1.0 + thickness * (g - 1.0) / h).ln() / g.ln()).round() as usize).max(1);
    (h, n, layer_ratio(h, n, thickness))
}

/// Turbulent flat-plate boundary layer thickness `0.37 x Re_x^-0.2` at `x` for the freestream of `atm` at `mach`.
pub fn turbulent_delta(x: f64, atm: &Atmosphere, mach: f64) -> f64 {
    let re = mach * atm.sound_speed * x / atm.kinematic_viscosity();
    0.37 * x * re.powf(-0.2)
}

/// Prism layer of a RANS mesh for the Mach number `mach`: first height for `opt.yplus` at [`BL_YPLUS_STATION`] of the
/// body length and the freestream of `atm` at `mach`; growth [`BL_GROWTH`] to a last layer of [`BL_TOP`] `wall_size`
/// ([`bl_layers`]), with fewer layers where that is thicker than [`BL_DELTA_FACTOR`] boundary layer thicknesses at the
/// body end (same Mach number) or [`BL_RADIUS_FRACTION`] of the largest body radius; base columns at most
/// [`BL_BASE_FRACTION`] of the base radius; and the retry of [`BL_ATTEMPTS`]. The layer is a function of the geometry,
/// the mesh options and `mach`; `opt.machs` is not read, so the mesh of a Mach number is the same whichever other Mach
/// numbers a run holds.
///
/// With `size_factor` other than 1 the layer of the unscaled mesh above gives the total thickness, which every level
/// keeps (the layer reaches the same distance from the wall, so the tetrahedra above it start at the same place);
/// the first height is multiplied by the factor and the growth ratio is raised to the power of the factor, so the
/// layer count follows from them. The size of the tetrahedra at the layer top ([`BlParams::top_size`]) is the factor
/// times that of the unscaled mesh (not the last layer of the scaled one, which only approximates the factor), and the
/// fan and the corner smoothing follow the scaled `wall_size`.
pub fn bl_params(opt: &CfdOptions, geom: &Geometry, atm: &Atmosphere, mach: f64) -> BlParams {
    let h1 = first_height(opt.yplus, BL_YPLUS_STATION * geom.length, atm, mach);
    let (mut layers, mut thickness) = bl_layers(h1, BL_TOP * opt.wall_size, BL_GROWTH);
    let radius = geom.profile.iter().map(|p| p.r).fold(geom.base_radius, f64::max);
    let cap = (BL_DELTA_FACTOR * turbulent_delta(geom.length, atm, mach)).min(BL_RADIUS_FRACTION * radius);
    while layers > 1 && thickness > cap {
        layers -= 1;
        thickness = h1 * (BL_GROWTH.powi(layers as i32) - 1.0) / (BL_GROWTH - 1.0);
    }
    // The size of the tetrahedra above the unscaled layer.
    let top_size = opt.level_length(opt.wall_size.min(h1 * BL_GROWTH.powi(layers as i32 - 1)));
    let (h1, layers, ratio) = if opt.size_factor == 1.0 { (h1, layers, BL_GROWTH) } else { scaled_layer(h1, thickness, opt.size_factor) };
    let wall_size = opt.level_wall_size();
    let mut next: Option<Box<BlParams>> = None;
    for &(smoothing, junction) in BL_ATTEMPTS.iter().rev() {
        next = Some(Box::new(BlParams {
            first_height: h1,
            layers,
            ratio,
            thickness,
            edge_blunt: BL_EDGE_BLUNT,
            smoothing,
            corner_smoothing: (2.0 * thickness / wall_size).round() as usize,
            junction,
            fan: BL_FAN,
            base_thickness: thickness.min(BL_BASE_FRACTION * geom.base_radius),
            top_size,
            retry: next,
        }));
    }
    *next.expect("BL_ATTEMPTS is not empty")
}

/// Fin set in the form the script needs (all lengths in metres, body frame).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FinParams {
    pub count: usize,
    pub x_le: f64,
    pub x_te: f64,
    pub tip_chord: f64,
    pub sweep: f64,
    pub span: f64,
    pub thickness: f64,
    pub body_radius: f64,
    /// Smallest body radius below the fin root (the fin is extended inside the body from half of it).
    pub inner_radius: f64,
}

/// Everything the script needs (written as `params.json`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MeshParams {
    pub out_su2: String,
    pub stats_json: String,
    pub length: f64,
    pub center_x: f64,
    pub farfield_radius: f64,
    /// Mesh only the half y >= 0 and keep the `symmetry` marker (SU2 half domain).
    pub symmetry: bool,
    /// Full domain of a y-symmetric layout: mesh the half and mirror it about y = 0 (no `symmetry` marker).
    pub y_mirror: bool,
    /// `half`, `full_mirror` (half mesh mirrored about y = 0), `full_box` (box farfield), `stl_box`, `stl_half`,
    /// `stl_half_full` (the STL's half mirrored to the full domain), `stl_quarter_half` or `stl_quarter_full`:
    /// part of the mesh hash.
    pub domain: String,
    /// `cad` (rebuilt geometry, `mesh_gmsh.py`) or `stl` (direct STL surface, `mesh_stl.py`).
    pub kind: String,
    /// STL surface: hash of the united surface the mesh was made from (empty for `cad`).
    pub union_hash: String,
    /// `stl`: file name of the united surface (binary STL, next to the script) and how it is prepared (`classify`, `none`).
    pub stl_surface: String,
    pub stl_remesh: String,
    /// `stl`: 3D algorithm of gmsh, 10 = HXT, 1 = Delaunay (the retry after an HXT failure).
    pub algorithm3d: u32,
    pub wall_size: f64,
    /// Surface element size on the fin faces ([`CfdOptions::fin_size_for`]); equal to `wall_size`: no fin refinement.
    pub fin_size: f64,
    pub max_size: f64,
    pub growth: f64,
    pub curvature_elements: usize,
    pub min_size_divisor: f64,
    /// Length of the conical tail fairing behind the base \[m\]; 0 = flat base.
    pub tail_length: f64,
    pub threads: usize,
    /// Roll of the fin set about the body axis \[deg\].
    pub fin_roll_deg: f64,
    /// Mesh the quarter domain and mirror it about z = 0 (exactly z-symmetric half-model mesh).
    pub z_mirror: bool,
    /// Body profile `(x, r)` from the nose tip to the base.
    pub profile: Vec<[f64; 2]>,
    pub fins: Option<FinParams>,
    /// Prismatic boundary layer (RANS on the rebuilt geometry); `None` = tetrahedra only.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bl: Option<BlParams>,
    /// Near-wake box of the RANS mesh ([`crate::wake_box`]); `None` = the mesh without it (and `bl_layer.py` as it is).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wake: Option<crate::wake_box::WakeBox>,
}

/// Douglas-Peucker simplification of the profile with tolerance `tol` (end points kept).
pub fn simplify(pts: &[[f64; 2]], tol: f64) -> Vec<[f64; 2]> {
    if pts.len() < 3 {
        return pts.to_vec();
    }
    let (a, b) = (pts[0], pts[pts.len() - 1]);
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let len = dx.hypot(dy).max(1e-300);
    let (mut worst, mut idx) = (0.0, 0);
    for (i, p) in pts.iter().enumerate().take(pts.len() - 1).skip(1) {
        let d = ((p[0] - a[0]) * dy - (p[1] - a[1]) * dx).abs() / len;
        if d > worst {
            (worst, idx) = (d, i);
        }
    }
    if worst <= tol {
        return vec![a, b];
    }
    let mut left = simplify(&pts[..=idx], tol);
    left.pop();
    left.extend(simplify(&pts[idx..], tol));
    left
}

/// Body profile and fin parameters of `geom`, the same construction as the `panel` mesh
/// (nose tip at the origin, fin root trailing edge flush with the base when within 0.5 % of it).
pub fn cad_description(geom: &Geometry) -> (Vec<[f64; 2]>, Option<FinParams>) {
    let l = geom.length;
    let mut pts = vec![[0.0, 0.0]];
    for p in &geom.profile {
        if p.x > 0.0 && p.x < l && p.x > pts.last().unwrap()[0] {
            pts.push([p.x, p.r]);
        }
    }
    pts.push([l, geom.base_radius]);
    let radius = |x: f64| {
        let k = pts.partition_point(|p| p[0] <= x).clamp(1, pts.len() - 1);
        let (a, b) = (pts[k - 1], pts[k]);
        a[1] + (b[1] - a[1]) * ((x - a[0]) / (b[0] - a[0])).clamp(0.0, 1.0)
    };
    let fins = geom.fins.as_ref().filter(|f| f.count > 0 && f.span > 0.0 && f.root_chord > 0.0 && f.thickness > 0.0).map(|f| {
        let x_le = f.x_le_root.max(0.0);
        let mut x_te = f.x_le_root + f.root_chord;
        if x_te >= l * 0.995 {
            x_te = l;
        }
        let inner = (0..=20).map(|i| radius(x_le + (x_te - x_le) * i as f64 / 20.0)).fold(f64::INFINITY, f64::min);
        FinParams {
            count: f.count,
            x_le,
            x_te,
            tip_chord: f.tip_chord,
            sweep: f.sweep,
            span: f.span,
            thickness: f.thickness,
            body_radius: f.body_radius,
            inner_radius: inner,
        }
    });
    (simplify(&pts, 5e-5 * l), fins)
}

/// Profile of the CFD body: [`cad_description`] plus the conical tail fairing of `tail_length`.
pub fn cfd_profile(geom: &Geometry, tail_length: f64) -> Vec<[f64; 2]> {
    let (mut prof, _) = cad_description(geom);
    if tail_length > 0.0 && geom.base_radius > 0.0 {
        prof.push([geom.length + tail_length, 0.0]);
    }
    prof
}

impl MeshParams {
    pub fn new(opt: &CfdOptions, geom: &Geometry, dir: &Path, threads: usize) -> Self {
        Self::with_base(opt, geom, dir, threads, CURVATURE_ELEMENTS, MIN_SIZE_DIVISOR)
    }

    /// [`MeshParams::new`] with the curvature count and the smallest-size divisor of the unscaled mesh given (the STL
    /// surface uses [`STL_CURVATURE_ELEMENTS`] and [`STL_MIN_SIZE_DIVISOR`]); the lengths are those of the refinement
    /// level of `opt.size_factor` ([`LevelSizes`]).
    pub fn with_base(opt: &CfdOptions, geom: &Geometry, dir: &Path, threads: usize, curvature_elements: usize, min_size_divisor: f64) -> Self {
        let length = geom.length;
        let r = opt.farfield * length;
        let p = |n: &str| dir.join(n).display().to_string();
        let (_, fins) = cad_description(geom);
        let tail_length = if opt.model == FlowModel::Euler { opt.tail_fairing * geom.base_radius } else { 0.0 };
        let profile = cfd_profile(geom, tail_length);
        let layout_y = y_symmetric_layout(fins.as_ref().map_or(0, |f| f.count), opt.fin_roll_deg);
        let (y_mirror, domain) = match (opt.symmetry, layout_y) {
            (true, _) => (false, "half"),
            (false, true) => (true, "full_mirror"),
            (false, false) => (false, "full_box"),
        };
        let sizes = LevelSizes::new(opt, fins.as_ref().map(|f| f.thickness), r, curvature_elements);
        MeshParams {
            out_su2: p("mesh.su2"),
            y_mirror,
            domain: domain.into(),
            kind: "cad".into(),
            union_hash: String::new(),
            stl_surface: String::new(),
            stl_remesh: String::new(),
            algorithm3d: 10,
            stats_json: p("mesh_stats.json"),
            length,
            center_x: 0.5 * length,
            farfield_radius: r,
            symmetry: opt.symmetry,
            wall_size: sizes.wall_size,
            fin_size: sizes.fin_size,
            max_size: sizes.max_size,
            growth: sizes.growth,
            curvature_elements: sizes.curvature_elements,
            min_size_divisor,
            tail_length,
            threads: threads.max(1),
            fin_roll_deg: opt.fin_roll_deg,
            z_mirror: opt.z_mirror_mesh,
            profile,
            fins,
            bl: None,
            wake: None,
        }
    }

    /// Parameters of the rebuilt geometry (`surface = "cad"`): [`MeshParams::new`] plus the prism layer for RANS
    /// ([`bl_params`] with the freestream `atm` at `mach`), which is meshed as the half model (no `z_mirror`), and the
    /// near-wake box when the options ask for it and the shape has a base plane ([`crate::wake_box`]). Euler ignores `mach`:
    /// its mesh serves every Mach number.
    pub fn cad(opt: &CfdOptions, geom: &Geometry, atm: &Atmosphere, mach: f64, dir: &Path, threads: usize) -> Self {
        let mut p = Self::new(opt, geom, dir, threads);
        if opt.model == FlowModel::Rans {
            let bl = bl_params(opt, geom, atm, mach);
            if opt.refines_wake() && crate::wake_box::applicability(geom, None) == crate::wake_box::Applicability::Applicable {
                p.wake = Some(crate::wake_box::request(geom, &bl, p.wall_size, p.growth));
            }
            p.bl = Some(bl);
            p.z_mirror = false;
        }
        p
    }
}

/// Mesh statistics (`mesh_stats.json` written by the script, completed by [`record_level`]).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MeshStats {
    pub nodes: usize,
    pub cells: usize,
    #[serde(default)]
    pub by_type: std::collections::BTreeMap<String, usize>,
    pub quality_sicn_min: f64,
    pub quality_sicn_mean: f64,
    #[serde(rename = "cells_sicn_below_0.05")]
    pub cells_bad: usize,
    #[serde(default)]
    pub wall_triangles: usize,
    #[serde(default)]
    pub seconds_setup: f64,
    #[serde(default)]
    pub seconds_mesh: f64,
    /// Prism layer (RANS): number of layers, first height and total thickness \[m\] (0 without a layer).
    #[serde(default)]
    pub bl_layers: usize,
    #[serde(default)]
    pub bl_first_height: f64,
    #[serde(default)]
    pub bl_thickness: f64,
    /// Inverted prisms of the written mesh (always 0: an invalid layer is a mesh error).
    #[serde(default)]
    pub bl_invalid: usize,
    /// Attempt of [`BL_ATTEMPTS`] that gave the mesh (1 = first; 0 without a layer).
    #[serde(default)]
    pub bl_attempt: usize,
    /// Size change at the layer top: height of the tetrahedron on a top face over the last layer height there (or
    /// its inverse), 99th percentile and largest.
    #[serde(default)]
    pub bl_top_ratio_p99: f64,
    #[serde(default)]
    pub bl_top_ratio_max: f64,
    /// Refinement level of the mesh (`aero.cfd.size_factor`).
    #[serde(default = "unit_size_factor")]
    pub size_factor: f64,
    /// Cell count and cell length by distance from the wall, see [`crate::size_bands`] (empty when they could not be
    /// computed).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub size_bands: Vec<SizeBand>,
    /// Counts of poor tetrahedra and of large size jumps at the layer top of the written mesh, which unlike the smallest
    /// SICN and the largest jump do not depend on one cell (`None` when they could not be computed).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub quality_counts: Option<QualityCounts>,
    /// Why the size bands and the quality counts could not be computed; recorded once, they are not computed again.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub analysis_error: Option<String>,
    /// RANS mesh of a configuration that asks for the fin-tip edge refinement: whether the mesh has it, the edge size, the
    /// tip faces and curves, the attempts and the quality rule ([`crate::tip_edges::TipRecord`]). `None` otherwise.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tip_refinement: Option<crate::tip_edges::TipRecord>,
    /// RANS mesh of a configuration with `wake_refinement = true`: whether the mesh has the near-wake box, the box and the cap,
    /// or why not ([`crate::wake_box::WakeRecord`]). `None` otherwise.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wake_refinement: Option<crate::wake_box::WakeRecord>,
}

impl Default for MeshStats {
    fn default() -> Self {
        Self {
            nodes: 0,
            cells: 0,
            by_type: Default::default(),
            quality_sicn_min: 0.0,
            quality_sicn_mean: 0.0,
            cells_bad: 0,
            wall_triangles: 0,
            seconds_setup: 0.0,
            seconds_mesh: 0.0,
            bl_layers: 0,
            bl_first_height: 0.0,
            bl_thickness: 0.0,
            bl_invalid: 0,
            bl_attempt: 0,
            bl_top_ratio_p99: 0.0,
            bl_top_ratio_max: 0.0,
            size_factor: unit_size_factor(),
            size_bands: Vec::new(),
            quality_counts: None,
            analysis_error: None,
            tip_refinement: None,
            wake_refinement: None,
        }
    }
}

fn unit_size_factor() -> f64 {
    1.0
}

/// SICN below which a tetrahedron counts as very flat.
pub const SICN_FLAT: f64 = 0.01;
/// Share of the tetrahedra with a SICN below [`SICN_FLAT`] above which [`quality_warnings`] warns (1 in 100 000). The Basic
/// Finner RANS levels at `size_factor` 1, 0.794 and 0.63 have 2.6e-6, 2.6e-6 and 6.4e-6 (an earlier mesh of the finest level,
/// with the tetrahedra above the layer 4 % larger, had 2.2e-5: counts of single cells vary from mesh to mesh).
pub const SICN_FLAT_FRACTION_WARN: f64 = 1e-5;
/// Size jump at the layer top (tetrahedron height over last layer height, or the inverse) that counts as large.
pub const BL_TOP_JUMP: f64 = 100.0;
/// Share of the faces at the layer top with a jump above [`BL_TOP_JUMP`] above which [`quality_warnings`] warns (1 in
/// 10 000). The same levels have 4.7e-5, 3.1e-5 and 9.9e-5 (the earlier mesh of the finest level had 3.0e-4).
pub const BL_TOP_JUMP_FRACTION_WARN: f64 = 1e-4;

/// The share of tetrahedra with a SICN below [`SICN_FLAT`] is above [`SICN_FLAT_FRACTION_WARN`] (`IY-F514`).
pub fn flat_cells_exceed(q: &QualityCounts) -> bool {
    q.tets > 0 && q.sicn_below_0_01 as f64 > SICN_FLAT_FRACTION_WARN * q.tets as f64
}

/// Warnings about the quality of the mesh (they do not stop a run), from the counts of [`QualityCounts`]: the share of
/// very flat tetrahedra, and for a mesh with a prism layer the share of layer-top faces with a large size jump. The smallest
/// SICN and the largest jump are one cell each and only reported; the counts are in `mesh_stats.json` for every level.
pub fn quality_warnings(stats: &MeshStats) -> Vec<String> {
    quality_warnings_at(stats, None)
}

/// [`quality_warnings`] for the mesh of one Mach number of a RANS run (`Some(mach)` names it in the message).
pub fn quality_warnings_at(stats: &MeshStats, mach: Option<f64>) -> Vec<String> {
    let mut w = Vec::new();
    let Some(q) = &stats.quality_counts else { return w };
    let at = mach.map_or(String::new(), |m| format!(" (mesh of M={m})"));
    if flat_cells_exceed(q) {
        w.push(format!(
            "[IY-F514] mesh quality{at}: {} of {} tetrahedra ({:.1e}) have a SICN below {SICN_FLAT} (smallest {:.4}; {} are below 0.05): flat tetrahedra make the \
             discretisation error of their neighbourhood larger than the cell size says; compare these counts between the levels of a grid study",
            q.sicn_below_0_01,
            q.tets,
            q.sicn_below_0_01 as f64 / q.tets as f64,
            q.sicn_min,
            q.sicn_below_0_05
        ));
    }
    if q.bl_top_faces > 0 && q.bl_top_faces_above_100 as f64 > BL_TOP_JUMP_FRACTION_WARN * q.bl_top_faces as f64 {
        w.push(format!(
            "[IY-F515] mesh quality{at}: at {} of {} faces at the top of the prism layer ({:.1e}) the height of the tetrahedron on the face and the height of \
             the last prism layer differ by a factor of more than {BL_TOP_JUMP} (largest {:.0}; 99.9 % of the faces are within {:.1}): the extremes are \
             single flat tetrahedra on the layer top, observed in front of the leading edge of the fins",
            q.bl_top_faces_above_100,
            q.bl_top_faces,
            q.bl_top_faces_above_100 as f64 / q.bl_top_faces as f64,
            q.bl_top_ratio_max,
            q.bl_top_ratio_p99_9
        ));
    }
    w
}

/// Records the refinement level, the size bands and the quality counts of the finished mesh `su2` in `stats`, and in
/// `stats_json` when they changed. They are computed from the mesh file unless `stats` has them (a mesh of an older stamp
/// has not) or an earlier attempt failed: that failure is recorded once and not tried again. They are a diagnostic, so
/// when they cannot be computed the mesh is still used. Returns whether `stats` changed.
pub(crate) fn record_level(stats: &mut MeshStats, su2: &Path, stats_json: &Path, size_factor: f64, length: f64) -> bool {
    let mut changed = stats.size_factor != size_factor;
    stats.size_factor = size_factor;
    if (stats.size_bands.is_empty() || stats.quality_counts.is_none()) && stats.analysis_error.is_none() {
        let layer = (stats.bl_layers > 0).then_some(stats.bl_thickness);
        match crate::size_bands::analyse(su2, length, layer) {
            Ok((bands, counts)) => {
                stats.size_bands = bands;
                stats.quality_counts = Some(counts);
            }
            Err(e) => {
                eprintln!("note: aero.cfd: the cell sizes by wall distance and the quality counts could not be computed (not tried again): {e:#}");
                stats.analysis_error = Some(format!("{e:#}"));
            }
        }
        changed = true;
    }
    if changed {
        // Keep the keys the mesher wrote; add the level, the bands and the counts.
        let merged = std::fs::read_to_string(stats_json).ok().and_then(|t| serde_json::from_str::<serde_json::Value>(&t).ok()).and_then(|mut v| {
            let o = v.as_object_mut()?;
            let ours = serde_json::to_value(&*stats).ok()?;
            for key in ["size_factor", "size_bands", "quality_counts", "analysis_error"] {
                match ours.get(key) {
                    Some(value) => o.insert(key.into(), value.clone()),
                    None => o.remove(key),
                };
            }
            serde_json::to_string_pretty(&v).ok()
        });
        if let Some(text) = merged {
            let _ = std::fs::write(stats_json, text);
        }
    }
    changed
}

/// A mesh on disk.
#[derive(Debug, Clone)]
pub struct MeshResult {
    /// The Mach number the mesh was made for (RANS: one mesh per Mach number); `None` for the mesh that serves every
    /// Mach number of the run (Euler).
    pub mach: Option<f64>,
    pub su2: PathBuf,
    pub hash: String,
    pub stats: MeshStats,
    pub cached: bool,
    /// `surface = "stl"`: repair, union and geometry fidelity of the wall.
    pub stl: Option<crate::stl_mesh::StlMeshInfo>,
    /// `surface = "step"`: import, registration against the STL, symmetry and domain.
    pub step: Option<crate::step_mesh::StepMeshInfo>,
    /// The unrounded hash the mesh was stamped with before ([`Stamp::previous`]): cases recorded under it are its cases.
    pub previous: Option<String>,
}

/// Hash of the geometry description, every setting that changes the mesh and the script itself. The numbers enter rounded to
/// [`crate::case::HASH_DIGITS`] significant digits ([`crate::case::hash_json`]), so that the mesh made on one machine is the
/// mesh of another whose floating-point sums differ in the last digit.
pub fn mesh_hash(params: &MeshParams) -> String {
    mesh_hash_of(params, crate::case::hash_json)
}

/// [`mesh_hash`] with the numbers as they are: the stamp of a mesh made before the numbers were rounded ([`stored_mesh`]).
pub fn unrounded_mesh_hash(params: &MeshParams) -> String {
    mesh_hash_of(params, |q| serde_json::to_string(q).unwrap_or_default())
}

fn mesh_hash_of(params: &MeshParams, json_of: impl Fn(&MeshParams) -> String) -> String {
    let mut q = params.clone();
    // Paths and thread count do not change the mesh.
    q.out_su2.clear();
    q.stats_json.clear();
    q.threads = 0;
    let json = json_of(&q);
    if q.kind == "stl" {
        hash_parts(&[json.as_bytes(), crate::stl_mesh::SCRIPT.as_bytes(), crate::stl_mesh::UNION_SCRIPT.as_bytes()])
    } else if let Some(w) = q.wake.as_ref() {
        // The near-wake box: the extended `bl_layer.py` and `wake_box.py`; without it the hash is that of the mesh without the key.
        let bl = crate::wake_box::bl_layer_script(Some(w));
        hash_parts(&[json.as_bytes(), SCRIPT.as_bytes(), WRITER.as_bytes(), bl.as_bytes(), crate::wake_box::SCRIPT.as_bytes()])
    } else {
        hash_parts(&[json.as_bytes(), SCRIPT.as_bytes(), WRITER.as_bytes(), BL_LAYER.as_bytes()])
    }
}

/// The record of the near-wake refinement of the RANS mesh of the parameters `wake` (the box the mesh was made with) for the
/// options `opt` on the shape `geom` with the base coverage `coverage` of a CAD B-rep: `None` when the options do not ask for
/// it, `applied` with the box, or `not_applicable` with the reason ([`crate::wake_box::applicability`]).
pub fn wake_record(opt: &CfdOptions, geom: &Geometry, coverage: Option<f64>, wake: Option<&crate::wake_box::WakeBox>) -> Option<crate::wake_box::WakeRecord> {
    if !opt.refines_wake() {
        return None;
    }
    Some(match (wake, crate::wake_box::applicability(geom, coverage)) {
        (Some(w), _) => crate::wake_box::WakeRecord::applied(w),
        (None, crate::wake_box::Applicability::NotApplicable(why)) => crate::wake_box::WakeRecord::not_applicable(why),
        (None, crate::wake_box::Applicability::Applicable) => crate::wake_box::WakeRecord::not_applicable("the mesh has no prism layer"),
    })
}

/// Runs a python script with the gmsh interpreter in `dir` (`script params`), logging to `log`.
/// Returns the log text; fails unless the process succeeds and the log contains `ok_token`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn run_python(py: &Path, prefix: Option<&Path>, dir: &Path, script: &str, params: &str, log: &str, ok_token: &str, what: &str) -> Result<String> {
    let out = tools::command(py, prefix)
        .arg(dir.join(script))
        .arg(dir.join(params))
        .current_dir(dir)
        // Unbuffered: the progress lines stay in the log when the process is killed.
        .env("PYTHONUNBUFFERED", "1")
        .output()
        .with_context(|| format!("cannot run {}", py.display()))?;
    let text = format!("{}{}", String::from_utf8_lossy(&out.stdout), String::from_utf8_lossy(&out.stderr));
    std::fs::write(dir.join(log), &text)?;
    if !out.status.success() || !text.contains(ok_token) {
        // The progress lines of gmsh use carriage returns; keep the last meaningful lines.
        let clean = text.replace('\r', "\n");
        let tail: Vec<&str> =
            clean.lines().filter(|l| !l.contains("%]")).collect::<Vec<_>>().into_iter().rev().take(12).collect::<Vec<_>>().into_iter().rev().collect();
        let killed = if out.status.success() || failure_kind(&out.status) == "gmsh meshing failed" {
            String::new()
        } else {
            format!(" ({})", failure_kind(&out.status).replacen("gmsh meshing was ", "", 1))
        };
        let tail = tail.join("\n");
        bail!("{}{what} failed{killed} (log: {}):\n{tail}", failure_code(&out.status, &tail), dir.join(log).display());
    }
    Ok(text)
}

/// The stamp of a finished mesh (`mesh.json`): the hash of the parameters it was made from and its statistics.
#[derive(Serialize, Deserialize)]
pub(crate) struct Stamp {
    pub(crate) hash: String,
    pub(crate) stats: MeshStats,
    /// The unrounded hash of a mesh stamped before the numbers of its hash were rounded, kept when it is stamped again under the
    /// rounded hash: its cases are recorded under it until a run records them again, and a run cut short in between still finds
    /// them.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub(crate) previous: Option<String>,
}

/// Writes the stamp of the mesh of the hash `hash` with the statistics `stats` (and the unrounded hash `previous`) to `path`.
pub(crate) fn write_stamp(path: &Path, hash: &str, stats: &MeshStats, previous: Option<&str>) -> Result<()> {
    let stamp = Stamp { hash: hash.to_string(), stats: stats.clone(), previous: previous.map(str::to_string) };
    Ok(std::fs::write(path, serde_json::to_string(&stamp)?)?)
}

/// Whether the stamp hash `stamped` of a mesh is the unrounded hash of a mesh of the rounded hash `hash`: the unrounded hash of the
/// parameters of the run (the machine that made the mesh), or that of the parameters stored with the mesh in `stored` when they
/// round to `hash` (another machine).
fn unrounded_stamp_of(stamped: &str, params: &MeshParams, hash: &str, stored: Option<MeshParams>) -> bool {
    stamped == unrounded_mesh_hash(params) || stored.is_some_and(|s| stamped == unrounded_mesh_hash(&s) && mesh_hash(&s) == hash)
}

/// The statistics and the unrounded hash ([`Stamp::previous`]) of the mesh in `dir` when the mesh file is there and its stamp is
/// of the parameters `params` of the hash `hash`: stamped with `hash`, or with the unrounded hash of a mesh made before the
/// numbers were rounded ([`unrounded_mesh_hash`] of `params`, or of the `params.json` stored with the mesh when they round to
/// `hash`). A mesh of the unrounded hash is stamped again with `hash`, the unrounded hash kept. A mesh of other settings
/// (another `size_factor` among them) is not served.
pub(crate) fn stored_mesh(dir: &Path, params: &MeshParams, hash: &str) -> Option<(MeshStats, Option<String>)> {
    let st = std::fs::read_to_string(dir.join("mesh.json")).ok().and_then(|t| serde_json::from_str::<Stamp>(&t).ok())?;
    if !dir.join("mesh.su2").exists() {
        return None;
    }
    if st.hash == hash {
        return Some((st.stats, st.previous));
    }
    let stored = std::fs::read_to_string(dir.join("params.json")).ok().and_then(|t| serde_json::from_str::<MeshParams>(&t).ok());
    if !unrounded_stamp_of(&st.hash, params, hash, stored) {
        return None;
    }
    let _ = write_stamp(&dir.join("mesh.json"), hash, &st.stats, Some(&st.hash));
    Some((st.stats, Some(st.hash)))
}

/// Code prefix of the headline of a failed mesher process: `IY-F011` when it was killed by a signal, none when the
/// log tail already carries the code of the script's own error (`IY-F02x`..`IY-F06x`), else `IY-F010`.
fn failure_code(status: &std::process::ExitStatus, tail: &str) -> &'static str {
    if failure_kind(status).contains("was killed") {
        "[IY-F011] "
    } else if tail.contains("[IY-F") {
        ""
    } else {
        "[IY-F010] "
    }
}

/// What went wrong with the mesher process: killed by a signal (`SIGKILL`, 9, is the out-of-memory killer) or failed.
fn failure_kind(status: &std::process::ExitStatus) -> String {
    #[cfg(unix)]
    {
        use std::os::unix::process::ExitStatusExt;
        if let Some(sig) = status.signal() {
            return format!(
                "gmsh meshing was killed by signal {sig}{}",
                if sig == 9 { " (most likely out of memory: close other programs or use a larger wall_size)" } else { "" }
            );
        }
    }
    let _ = status;
    "gmsh meshing failed".into()
}

/// Name of the mesh directory below the working directory: `mesh-M<mach>` for RANS (one mesh per Mach number; `mach` in
/// its shortest exact decimal form, so two different Mach numbers never share a slot), `mesh` for Euler (one mesh for
/// all Mach numbers).
pub fn mesh_slot(model: FlowModel, mach: f64) -> String {
    match model {
        FlowModel::Rans => format!("mesh-M{mach}"),
        FlowModel::Euler => "mesh".to_string(),
    }
}

/// The directory of the mesh for `mach` below `workdir` ([`mesh_slot`]).
pub fn mesh_dir(opt: &CfdOptions, workdir: &Path, mach: f64) -> PathBuf {
    workdir.join(mesh_slot(opt.model, mach))
}

/// The Mach numbers a run needs a mesh for: every Mach number of `opt.machs` for RANS (the layer follows the freestream of
/// the case), the largest one alone for Euler (its mesh serves them all and does not depend on the Mach number).
pub fn mesh_machs(opt: &CfdOptions) -> Vec<f64> {
    match opt.model {
        FlowModel::Rans => opt.machs.clone(),
        FlowModel::Euler => vec![opt.machs.iter().copied().fold(0.0, f64::max)],
    }
}

/// Layout of the RANS meshes of a run of several Mach numbers: one mesh per Mach number, each with the prism layer of its own
/// freestream. Part of the table cache key of such a run ([`table_stamp`]); raise it when a change alters the meshes of a RANS
/// run of several Mach numbers without changing its configuration.
pub const RANS_MESH_LAYOUT: u32 = 1;

/// The layout stamp the table cache key of a CFD run carries: [`RANS_MESH_LAYOUT`] for RANS with more than one Mach number,
/// `None` otherwise. A run of one Mach number has one mesh of its own and Euler has one mesh whatever the Mach numbers are, so
/// the layout does not enter their cache keys.
pub fn table_stamp(opt: &CfdOptions) -> Option<u32> {
    (opt.model == FlowModel::Rans && opt.machs.len() > 1).then_some(RANS_MESH_LAYOUT)
}

/// The error of the mesh of one Mach number of a RANS run with the Mach number named after its code (`[IY-F010] RANS mesh of
/// M = 1.832: gmsh meshing failed ...`; an uncoded error gets the text in front): a run builds several meshes, and the
/// failed one must be told.
pub(crate) fn mesh_error_at(e: anyhow::Error, mach: f64) -> anyhow::Error {
    anyhow::anyhow!("{}", crate::scoped(&format!("RANS mesh of M = {mach}:"), &format!("{e:#}")))
}

/// The line printed as the mesh of one Mach number of a RANS run is ready (a run holds one per Mach number and meshes them
/// one after the other, so the line tells how far the meshing is).
pub(crate) fn mach_mesh_note(mach: f64, index: usize, count: usize, stats: &MeshStats, cached: bool) -> String {
    let how = if cached { "cached".to_string() } else { format!("built in {:.0} s", stats.seconds_setup + stats.seconds_mesh) };
    format!(
        "note: aero.cfd: RANS mesh {}/{count} (M = {mach}): {} cells, {} prism layers, first height {:.2e} m, {how}",
        index + 1,
        stats.cells,
        stats.bl_layers,
        stats.bl_first_height
    )
}

/// The mesh made for the Mach number `mach` as `ensure_mesh` builds it: its directory, parameters and hash. All three are
/// functions of the geometry, the mesh options and `mach`; the other Mach numbers of the run do not enter.
#[derive(Debug, Clone)]
pub struct MeshPlan {
    pub dir: PathBuf,
    pub params: MeshParams,
    pub hash: String,
}

impl MeshPlan {
    /// The mesh file the cases of this Mach number read.
    pub fn su2(&self) -> PathBuf {
        self.dir.join("mesh.su2")
    }
}

/// The plan of the rebuilt geometry (`surface = "cad"`) for `mach`; no file is touched.
pub fn plan_mesh(opt: &CfdOptions, geom: &Geometry, atm: &Atmosphere, mach: f64, workdir: &Path, threads: usize) -> MeshPlan {
    let dir = mesh_dir(opt, workdir, mach);
    let params = MeshParams::cad(opt, geom, atm, mach, &dir, threads);
    let hash = mesh_hash(&params);
    MeshPlan { dir, params, hash }
}

/// Meshes (or reuses the cached mesh) for the Mach number `mach` into its directory ([`mesh_dir`]: `<workdir>/mesh-M<mach>/`
/// for RANS, `<workdir>/mesh/` for Euler, which ignores `mach`). `atm` is the freestream of the cases (prism layer height
/// of RANS).
pub fn ensure_mesh(opt: &CfdOptions, geom: &Geometry, atm: &Atmosphere, mach: f64, workdir: &Path, threads: usize) -> Result<MeshResult> {
    let MeshPlan { dir, params, hash } = plan_mesh(opt, geom, atm, mach, workdir, threads);
    std::fs::create_dir_all(&dir).with_context(|| format!("cannot create {}", dir.display()))?;
    if params.bl.is_some() && params.domain == "full_box" {
        bail!(
            "[IY-F012] aero.cfd: the RANS boundary-layer mesh needs a fin layout symmetric about the y = 0 plane (fin_roll_deg = {} with {} fins is not): \
             use a symmetric fin_roll_deg (for example 0 or 45 with 4 fins) or model = \"euler\"",
            opt.fin_roll_deg,
            cad_description(geom).1.map_or(0, |f| f.count)
        );
    }
    let mach = (opt.model == FlowModel::Rans).then_some(mach);
    let su2 = dir.join("mesh.su2");
    let stamp_path = dir.join("mesh.json");
    let wake = wake_record(opt, geom, None, params.wake.as_ref());
    if let Some((mut stats, previous)) = stored_mesh(&dir, &params, &hash) {
        if record_level(&mut stats, &su2, Path::new(&params.stats_json), opt.size_factor, params.length) {
            write_stamp(&stamp_path, &hash, &stats, previous.as_deref())?;
        }
        if let Some(w) = &wake {
            crate::wake_box::record_in_stats_file(Path::new(&params.stats_json), w);
        }
        stats.wake_refinement = wake;
        return Ok(MeshResult { mach, su2, hash, stats, cached: true, stl: None, step: None, previous });
    }
    let _ = std::fs::remove_file(&stamp_path);
    let tools = tools::check_tools(opt, &[]);
    if !tools.gmsh.ok() {
        bail!("{}", crate::not_installed_message(&tools, opt));
    }
    std::fs::write(dir.join("mesh_gmsh.py"), SCRIPT)?;
    std::fs::write(dir.join("su2_writer.py"), WRITER)?;
    crate::wake_box::write_scripts(&dir, params.wake.as_ref())?;
    let _ = std::fs::remove_file(dir.join("params_retry.json"));
    std::fs::write(dir.join("params.json"), serde_json::to_string_pretty(&params)?)?;
    let py = tools.gmsh.path.clone().context("no python with gmsh")?;
    let out = tools::command(&py, tools.prefix.as_deref())
        .arg(dir.join("mesh_gmsh.py"))
        .arg(dir.join("params.json"))
        .current_dir(&dir)
        // Unbuffered: the progress lines stay in the log when the process is killed.
        .env("PYTHONUNBUFFERED", "1")
        .output()
        .with_context(|| format!("cannot run {}", py.display()))?;
    let log = format!("{}{}", String::from_utf8_lossy(&out.stdout), String::from_utf8_lossy(&out.stderr));
    std::fs::write(dir.join("mesh.log"), &log)?;
    if !out.status.success() || !log.contains("MESH_OK") {
        let tail: Vec<&str> = log.lines().rev().take(15).collect::<Vec<_>>().into_iter().rev().collect();
        let tail = tail.join("\n");
        bail!("{}{} (log: {}):\n{tail}", failure_code(&out.status, &tail), failure_kind(&out.status), dir.join("mesh.log").display());
    }
    let mut stats: MeshStats = serde_json::from_str(&std::fs::read_to_string(&params.stats_json)?).context("bad mesh_stats.json")?;
    record_level(&mut stats, &su2, Path::new(&params.stats_json), opt.size_factor, params.length);
    write_stamp(&stamp_path, &hash, &stats, None)?;
    if let Some(w) = &wake {
        crate::wake_box::record_in_stats_file(Path::new(&params.stats_json), w);
    }
    stats.wake_refinement = wake;
    Ok(MeshResult { mach, su2, hash, stats, cached: false, stl: None, step: None, previous: None })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_tmp::TempDir;
    use aero::atmosphere::AtmosphereModel;

    /// The Mach number of the meshes that do not test the Mach dependence.
    const M: f64 = 2.0;

    #[test]
    fn first_height_is_flat_plate_estimate() {
        let atm = AtmosphereModel::default().at(0.0);
        let y = first_height(1.0, 1.6, &atm, 0.8);
        assert!(y > 1e-6 && y < 1e-4, "{y}");
        assert!((first_height(2.0, 1.6, &atm, 0.8) / y - 2.0).abs() < 1e-12);
        assert!(first_height(1.0, 1.6, &atm, 2.0) < y);
        let o = CfdOptions { machs: vec![0.3, 2.0], wall_size: 0.005, ..Default::default() };
        let h1 = first_height(1.0, BL_YPLUS_STATION * 1.6, &atm, 2.0);
        assert!((wall_yplus(&o, 1.6, &atm, M) - h1 / first_height(1.0, 1.6, &atm, 2.0)).abs() < 1e-9);
    }

    fn sample_geom() -> Geometry {
        use geom::sample::SampleRocket;
        geom::extract(&SampleRocket::default().mesh(), &geom::ExtractOptions::default()).unwrap()
    }

    #[test]
    fn params_and_script_agree() {
        let o = CfdOptions::default();
        let g = sample_geom();
        let p = MeshParams::new(&o, &g, Path::new("/w"), 4);
        assert!((p.farfield_radius - 20.0 * g.length).abs() < 1e-12);
        assert!((p.max_size - 2.0 * g.length).abs() < 1e-12);
        assert!((p.center_x - 0.5 * g.length).abs() < 1e-12);
        let j = serde_json::to_value(&p).unwrap();
        // Every key a script reads must be provided.
        let mut n = 0;
        for (name, script) in [("mesh_gmsh.py", SCRIPT), ("mesh_stl.py", crate::stl_mesh::SCRIPT), ("stl_union.py", crate::stl_mesh::UNION_SCRIPT)] {
            let mut keys = 0;
            for line in script.lines() {
                let mut rest = line;
                while let Some(i) = rest.find("p[\"") {
                    rest = &rest[i + 3..];
                    let key = &rest[..rest.find('"').unwrap()];
                    // The union script has its own small parameter file.
                    if name != "stl_union.py" {
                        assert!(j.get(key).is_some(), "{name} reads missing key {key}");
                    } else {
                        assert!(["components", "out_stl", "report_json"].contains(&key), "{key}");
                    }
                    keys += 1;
                    n += 1;
                }
            }
            assert!(keys >= 3, "{name}");
        }
        assert!(n > 20);
        for name in ["wall", "base", "farfield", "fluid"] {
            assert!(crate::stl_mesh::SCRIPT.contains(&format!("\"{name}\"")), "{name}");
        }
        assert!(
            crate::stl_mesh::SCRIPT.contains("Mesh.Algorithm3D")
                && crate::stl_mesh::SCRIPT.contains("classifySurfaces")
                && crate::stl_mesh::UNION_SCRIPT.contains("batch_boolean")
        );
        for name in ["wall", "base", "farfield", "symmetry", "fluid"] {
            assert!(SCRIPT.contains(&format!("\"{name}\"")), "{name}");
        }
        assert!(SCRIPT.contains("occ.fuse") && SCRIPT.contains("occ.cut") && SCRIPT.contains("Mesh.Algorithm3D"));
        assert!(SCRIPT.contains("bl_layer.build(") && BL_LAYER.contains("def column_heights(") && SCRIPT.contains("Geometry.Tolerance"));
        for f in ["def write(", "def mirror(", "def orient(", "def check(", "def unmarked_faces("] {
            assert!(WRITER.contains(f), "{f}");
        }
    }

    #[cfg(unix)]
    #[test]
    fn run_python_names_a_killed_process() {
        let dir = TempDir::new("run_python_kill");
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("die.sh"), "echo started\nkill -9 $$\n").unwrap();
        std::fs::write(dir.join("p.json"), "{}").unwrap();
        let e = run_python(Path::new("/bin/sh"), None, &dir, "die.sh", "p.json", "log.txt", "OK", "the test mesher").unwrap_err().to_string();
        assert!(
            e.starts_with("[IY-F011] ") && e.contains("the test mesher failed (killed by signal 9 (most likely out of memory") && e.contains("started"),
            "{e}"
        );
        std::fs::write(dir.join("fail.sh"), "echo nope\nexit 1\n").unwrap();
        let e = run_python(Path::new("/bin/sh"), None, &dir, "fail.sh", "p.json", "log.txt", "OK", "the test mesher").unwrap_err().to_string();
        assert!(e.starts_with("[IY-F010] the test mesher failed (log:"), "{e}");
        // The script's own coded error is the headline: the wrapper adds no second code.
        std::fs::write(dir.join("coded.sh"), "echo '[IY-F023] mesh error: the volume mesh is empty'\nexit 1\n").unwrap();
        let e = run_python(Path::new("/bin/sh"), None, &dir, "coded.sh", "p.json", "log.txt", "OK", "the test mesher").unwrap_err().to_string();
        assert!(e.starts_with("the test mesher failed (log:") && e.matches("IY-F").count() == 1, "{e}");
    }

    #[cfg(unix)]
    #[test]
    fn a_killed_mesher_is_reported_as_such() {
        use std::os::unix::process::ExitStatusExt;
        let killed = failure_kind(&std::process::ExitStatus::from_raw(9));
        assert!(killed.contains("killed by signal 9") && killed.contains("out of memory"), "{killed}");
        assert_eq!(failure_kind(&std::process::ExitStatus::from_raw(1 << 8)), "gmsh meshing failed");
    }

    #[test]
    fn bl_layers_grow_to_the_top_height() {
        for (h1, top) in [(5.7e-7, 6.5e-3), (5.7e-7, 3.25e-3), (1e-5, 2e-3), (1e-4, 1.2e-3)] {
            let (n, t) = bl_layers(h1, top, 1.2);
            let last = h1 * 1.2f64.powi(n as i32 - 1);
            assert!(last >= top * (1.0 - 1e-9) && last < 1.2 * top, "{h1} {top}: {n} {last}");
            let total: f64 = (0..n).map(|i| h1 * 1.2f64.powi(i as i32)).sum();
            assert!((total / t - 1.0).abs() < 1e-9, "{total} {t}");
        }
        // 5 mm wall size at y+ 1 on the sample: 52 layers, 37 mm (last layer 6.5 mm).
        let (n, t) = bl_layers(5.715e-7, 1.3 * 0.005, 1.2);
        assert_eq!(n, 53);
        assert!(t > 0.03 && t < 0.045, "{t}");
        assert_eq!(bl_layers(1e-3, 8e-4, 1.2), (1, 1e-3));
    }

    #[test]
    fn bl_thickness_is_capped_by_the_boundary_layer_and_the_body_radius() {
        let g = sample_geom();
        let atm = AtmosphereModel::default().at(0.0);
        let radius = g.profile.iter().map(|p| p.r).fold(g.base_radius, f64::max);
        let o = |w: f64| CfdOptions { model: FlowModel::Rans, wall_size: w, ..Default::default() };
        // 8 mm: the growth law alone gives about 65 mm (more than the body radius); the cap is the smaller of 1.5 delta
        // at the body end (M 0.8, the Mach number of the mesh) and half the body radius.
        let b = bl_params(&o(0.008), &g, &atm, 0.8);
        let cap = (BL_DELTA_FACTOR * turbulent_delta(g.length, &atm, 0.8)).min(BL_RADIUS_FRACTION * radius);
        let (n_law, t_law) = bl_layers(b.first_height, BL_TOP * 0.008, BL_GROWTH);
        assert!(t_law > 0.06 && b.thickness <= cap && b.layers < n_law, "{b:?} {t_law}");
        // As many layers as fit: one more would pass the cap.
        assert!(b.first_height * (BL_GROWTH.powi(b.layers as i32 + 1) - 1.0) / (BL_GROWTH - 1.0) > cap);
        // The tetrahedra at the top start from the last layer height, smaller than the wall size.
        let last = b.first_height * BL_GROWTH.powi(b.layers as i32 - 1);
        assert!((b.top_size - last).abs() < 1e-15 && b.top_size < 0.008, "{b:?}");
        assert!(b.base_thickness <= BL_BASE_FRACTION * g.base_radius + 1e-15);
        // 2.5 mm stays uncapped (about 22 mm) and keeps the wall size at the top.
        let c = bl_params(&o(0.0025), &g, &atm, 0.8);
        assert_eq!((c.layers, c.thickness), bl_layers(c.first_height, BL_TOP * 0.0025, BL_GROWTH));
        assert_eq!(c.top_size, 0.0025);
        // A lower Mach number has the thicker boundary layer; the cap of a mesh is that of its own Mach number, not of the
        // lowest one of the run.
        assert!(turbulent_delta(g.length, &atm, 0.3) > turbulent_delta(g.length, &atm, 2.0));
        let hi = bl_params(&o(0.008), &g, &atm, 3.0);
        let cap_hi = (BL_DELTA_FACTOR * turbulent_delta(g.length, &atm, 3.0)).min(BL_RADIUS_FRACTION * radius);
        assert!(hi.thickness <= cap_hi && hi.first_height < b.first_height, "{hi:?}");
        assert!(hi.thickness <= b.thickness, "{} {}", hi.thickness, b.thickness);
        let delta = turbulent_delta(1.0, &atm, 0.8);
        assert!(delta > 0.01 && delta < 0.02, "{delta}");
    }

    #[test]
    fn rans_rejects_a_fin_layout_asymmetric_about_y() {
        let g = sample_geom();
        let atm = AtmosphereModel::default().at(0.0);
        let dir = TempDir::new("rans_box");
        let opt = CfdOptions { model: FlowModel::Rans, symmetry: false, fin_roll_deg: 10.0, ..Default::default() };
        // Checked before gmsh runs, so the test needs no tools.
        let e = ensure_mesh(&opt, &g, &atm, M, &dir, 1).unwrap_err().to_string();
        assert!(e.contains("symmetric about the y = 0 plane") && e.contains("fin_roll_deg = 10"), "{e}");
    }

    #[test]
    fn rans_gets_a_prism_layer_and_euler_is_unchanged() {
        let g = sample_geom();
        let atm = AtmosphereModel::default().at(0.0);
        let euler = CfdOptions::default();
        let rans = CfdOptions { model: FlowModel::Rans, ..euler.clone() };
        let dir = Path::new("/a");
        // Euler: the CAD parameters are those of `new` (no `bl` key in params.json, so the same hash inputs).
        let e = MeshParams::cad(&euler, &g, &atm, M, dir, 4);
        assert!(e.bl.is_none() && e.z_mirror);
        assert_eq!(serde_json::to_string(&e).unwrap(), serde_json::to_string(&MeshParams::new(&euler, &g, dir, 4)).unwrap());
        assert!(!serde_json::to_string(&e).unwrap().contains("\"bl\""));
        // y+ changes the hash of RANS only.
        let e2 = MeshParams::cad(&CfdOptions { yplus: 5.0, ..euler.clone() }, &g, &atm, M, dir, 4);
        assert_eq!(mesh_hash(&e), mesh_hash(&e2));
        let r = MeshParams::cad(&rans, &g, &atm, M, dir, 4);
        let r2 = MeshParams::cad(&CfdOptions { yplus: 5.0, ..rans.clone() }, &g, &atm, M, dir, 4);
        assert_ne!(mesh_hash(&r), mesh_hash(&r2));
        assert_ne!(mesh_hash(&r), mesh_hash(&e));
        // The layer: half model without the quarter mirror, flat base, first height from the nose station.
        let bl = r.bl.as_ref().unwrap();
        assert!(!r.z_mirror && r.tail_length == 0.0 && r.domain == "half");
        assert!((bl.first_height - first_height(1.0, BL_YPLUS_STATION * g.length, &atm, M)).abs() < 1e-15);
        let (n, t) = bl_layers(bl.first_height, BL_TOP * rans.wall_size, BL_GROWTH);
        assert!(bl.layers == n && bl.thickness == t && bl.ratio == BL_GROWTH && bl.corner_smoothing > 0, "{bl:?}");
        assert!(bl.top_size == rans.wall_size && bl.base_thickness == t.min(BL_BASE_FRACTION * g.base_radius), "{bl:?}");
        // The attempts in order, each the retry of the previous one.
        let mut a = Some(bl);
        for &(smoothing, junction) in &BL_ATTEMPTS {
            let b = a.expect("attempt");
            assert!(b.layers == n && b.smoothing == smoothing && b.junction == junction && b.edge_blunt == BL_EDGE_BLUNT, "{b:?}");
            a = b.retry.as_deref();
        }
        assert!(a.is_none());
        // y+ of the first layer at the body length is below the target (thinner boundary layer at the nose station).
        let y = wall_yplus(&rans, g.length, &atm, M);
        assert!(y > 0.3 && y < 1.0, "{y}");
        // Full domain of the symmetric layout: the half mesh mirrored.
        let f = MeshParams::cad(&CfdOptions { symmetry: false, ..rans.clone() }, &g, &atm, M, dir, 4);
        assert!(f.y_mirror && !f.z_mirror && f.bl.is_some());
        // Every key the script reads from `bl` is provided.
        let j = serde_json::to_value(bl).unwrap();
        let mut n = 0;
        for line in SCRIPT.lines().chain(BL_LAYER.lines()) {
            let mut rest = line;
            while let Some(i) = rest.find("bl[\"") {
                rest = &rest[i + 4..];
                let key = &rest[..rest.find('"').unwrap()];
                assert!(j.get(key).is_some(), "mesh_gmsh.py / bl_layer.py reads missing bl key {key}");
                n += 1;
            }
        }
        assert!(n >= 5, "{n}");
    }

    #[test]
    fn a_rans_mesh_depends_on_its_own_mach_number_and_not_on_the_others_of_the_run() {
        let g = sample_geom();
        let atm = AtmosphereModel::default().at(0.0);
        let work = Path::new("/w");
        let rans = |machs: &[f64]| CfdOptions { machs: machs.to_vec(), ..CfdOptions::rans() };
        let (alone, three) = (rans(&[1.832]), rans(&[1.832, 2.375, 3.147]));
        // M 1.832 alone and inside {1.832, 2.375, 3.147}: the same slot, parameters and hash.
        let a = plan_mesh(&alone, &g, &atm, 1.832, work, 4);
        let b = plan_mesh(&three, &g, &atm, 1.832, work, 4);
        assert_eq!(a.hash, b.hash);
        assert_eq!(serde_json::to_string(&a.params).unwrap(), serde_json::to_string(&b.params).unwrap());
        assert_eq!((a.dir.as_path(), b.dir.as_path()), (Path::new("/w/mesh-M1.832"), Path::new("/w/mesh-M1.832")));
        assert_eq!(a.su2(), Path::new("/w/mesh-M1.832/mesh.su2"));
        // The mesh of every other Mach number of the run has its own slot and its own layer: the first height follows the
        // freestream of that Mach number, thinner at the higher one, and the thickness cap is that of the same Mach number.
        let plans: Vec<MeshPlan> = three.machs.iter().map(|&m| plan_mesh(&three, &g, &atm, m, work, 4)).collect();
        for (i, p) in plans.iter().enumerate() {
            let bl = p.params.bl.as_ref().unwrap();
            let m = three.machs[i];
            assert!((bl.first_height - first_height(three.yplus, BL_YPLUS_STATION * g.length, &atm, m)).abs() < 1e-15, "M {m}");
            assert_eq!(p.dir, work.join(format!("mesh-M{m}")));
            for q in &plans[..i] {
                assert!(p.hash != q.hash && p.dir != q.dir);
                assert!(bl.first_height < q.params.bl.as_ref().unwrap().first_height);
            }
        }
        // Two Mach numbers closer than the three decimals of the case directories still have two slots.
        assert_ne!(mesh_dir(&three, work, 1.0001), mesh_dir(&three, work, 1.0002));
        // The estimated y+ is the same at every Mach number (the layer follows the freestream, the ratio to the flat plate does not).
        let y = |m: f64| wall_yplus(&three, g.length, &atm, m);
        assert!((y(1.832) / y(3.147) - 1.0).abs() < 1e-12);
        // Euler has no y+ rule: one slot and one set of parameters for every Mach number, whatever the others are.
        let euler = |machs: &[f64]| CfdOptions { machs: machs.to_vec(), ..Default::default() };
        let e1 = plan_mesh(&euler(&[0.8]), &g, &atm, 0.8, work, 4);
        let e2 = plan_mesh(&euler(&[0.8, 2.0, 3.0]), &g, &atm, 2.0, work, 4);
        assert_eq!((e1.hash.as_str(), e1.dir.as_path()), (e2.hash.as_str(), Path::new("/w/mesh")));
        assert_eq!(e1.dir, e2.dir);
        assert!(e1.params.bl.is_none());
        // The Mach numbers a run meshes: every one for RANS, the largest alone for Euler.
        assert_eq!(mesh_machs(&three), vec![1.832, 2.375, 3.147]);
        assert_eq!(mesh_machs(&euler(&[0.8, 2.0, 3.0])), vec![3.0]);
        assert_eq!(
            (mesh_slot(FlowModel::Rans, 2.0), mesh_slot(FlowModel::Rans, 1.832), mesh_slot(FlowModel::Euler, 1.832)),
            ("mesh-M2".into(), "mesh-M1.832".into(), "mesh".into())
        );
    }

    #[test]
    fn the_error_of_a_mesh_names_the_mach_number_after_its_code() {
        let e = anyhow::anyhow!("[IY-F010] gmsh meshing failed (log: /w/mesh-M1.832/mesh.log):\nlast line");
        assert_eq!(mesh_error_at(e, 1.832).to_string(), "[IY-F010] RANS mesh of M = 1.832: gmsh meshing failed (log: /w/mesh-M1.832/mesh.log):\nlast line");
        // Without a code the name leads; the causes of a chain stay in the message.
        let e = anyhow::anyhow!("no python with gmsh").context("cannot run the mesher");
        assert_eq!(mesh_error_at(e, 2.0).to_string(), "RANS mesh of M = 2: cannot run the mesher: no python with gmsh");
    }

    #[test]
    fn only_a_rans_run_of_several_mach_numbers_changes_the_table_cache_key() {
        let at = |model: FlowModel, machs: &[f64]| table_stamp(&CfdOptions { model, machs: machs.to_vec(), ..Default::default() });
        assert_eq!(at(FlowModel::Rans, &[1.832, 2.375]), Some(RANS_MESH_LAYOUT));
        // One Mach number has the mesh it always had; Euler has one mesh whatever the Mach numbers are.
        assert_eq!(at(FlowModel::Rans, &[1.832]), None);
        assert_eq!((at(FlowModel::Euler, &[1.832]), at(FlowModel::Euler, &[0.8, 1.832, 3.0])), (None, None));
    }

    #[test]
    fn a_ready_rans_mesh_is_served_from_the_slot_of_its_mach_number() {
        let g = sample_geom();
        let atm = AtmosphereModel::default().at(0.0);
        let dir = TempDir::new("mach_slots");
        // No tools: a mesh that is not cached cannot be built here, so a call that returns is a cache hit.
        let opt = |machs: &[f64]| CfdOptions { machs: machs.to_vec(), prefix: "/nonexistent-cfd-prefix".into(), ..CfdOptions::rans() };
        let ready = |machs: &[f64], m: f64, cells: usize| {
            let p = plan_mesh(&opt(machs), &g, &atm, m, &dir, 4);
            std::fs::create_dir_all(&p.dir).unwrap();
            std::fs::write(p.su2(), "fake").unwrap();
            let stats = MeshStats {
                nodes: 7,
                cells,
                bl_layers: 3,
                size_factor: 1.0,
                size_bands: vec![SizeBand { name: "0..T".into(), from_m: 0.0, to_m: None, cells: 1, median_m: None, p90_m: None }],
                ..Default::default()
            };
            std::fs::write(p.dir.join("mesh.json"), serde_json::to_string(&Stamp { hash: p.hash.clone(), stats, previous: None }).unwrap()).unwrap();
            p.hash
        };
        // The mesh of M 1.832 was made in a run of one Mach number; a run of three finds it, and the others are not there.
        let h1 = ready(&[1.832], 1.832, 11);
        let h2 = ready(&[1.832, 2.375, 3.147], 2.375, 22);
        let three = [1.832, 2.375, 3.147];
        let r1 = ensure_mesh(&opt(&three), &g, &atm, 1.832, &dir, 4).unwrap();
        let r2 = ensure_mesh(&opt(&three), &g, &atm, 2.375, &dir, 4).unwrap();
        assert!(r1.cached && r2.cached && r1.hash == h1 && r2.hash == h2);
        assert_eq!((r1.mach, r2.mach, r1.stats.cells, r2.stats.cells), (Some(1.832), Some(2.375), 11, 22));
        assert_eq!(r1.su2, dir.join("mesh-M1.832/mesh.su2"));
        let p3 = plan_mesh(&opt(&three), &g, &atm, 3.147, &dir, 4);
        assert!(stored_mesh(&p3.dir, &p3.params, &p3.hash).is_none(), "M 3.147 has no mesh yet");
        assert!(stored_mesh(&dir.join("mesh-M2.375"), &p3.params, &p3.hash).is_none(), "the mesh of M 2.375 is not the mesh of M 3.147");
        // The note a run prints as each mesh is ready.
        let note = mach_mesh_note(
            2.375,
            1,
            3,
            &MeshStats { cells: 1310510, bl_layers: 43, bl_first_height: 4.16e-7, seconds_setup: 1.0, seconds_mesh: 20.4, ..Default::default() },
            false,
        );
        assert_eq!(note, "note: aero.cfd: RANS mesh 2/3 (M = 2.375): 1310510 cells, 43 prism layers, first height 4.16e-7 m, built in 21 s");
        assert!(mach_mesh_note(1.0, 0, 1, &MeshStats::default(), true).ends_with("cached"));
        // The quality warnings name the Mach number of the mesh.
        let bad =
            MeshStats { bl_layers: 42, quality_counts: Some(QualityCounts { tets: 1000, sicn_below_0_01: 500, ..Default::default() }), ..Default::default() };
        assert!(quality_warnings_at(&bad, Some(1.832))[0].starts_with("[IY-F514] mesh quality (mesh of M=1.832): 500 of 1000"));
        assert!(quality_warnings(&bad)[0].starts_with("[IY-F514] mesh quality: 500 of 1000"));
    }

    #[test]
    fn the_share_of_flat_tetrahedra_is_that_of_iy_f514() {
        // 1 in 100 000 is not above it, 1.1 in 100 000 is; a mesh without tetrahedra has none.
        let q = |t, f| QualityCounts { tets: t, sicn_below_0_01: f, ..Default::default() };
        assert!(!flat_cells_exceed(&q(1_000_000, 10)) && flat_cells_exceed(&q(1_000_000, 11)) && !flat_cells_exceed(&q(0, 0)));
    }

    #[test]
    fn fin_size_reaches_the_params_and_the_hash() {
        let g = sample_geom();
        let t = g.fins.as_ref().unwrap().thickness;
        let atm = AtmosphereModel::default().at(0.0);
        // Euler: a quarter of the fin thickness below wall_size; the script refines the fin faces with it.
        let e = MeshParams::cad(&CfdOptions { wall_size: 0.006, ..Default::default() }, &g, &atm, M, Path::new("/a"), 4);
        assert!((e.fin_size - t / 4.0).abs() < 1e-12 && e.fin_size < e.wall_size, "{} {t}", e.fin_size);
        assert!(serde_json::to_value(&e).unwrap().get("fin_size").is_some());
        let ew =
            MeshParams::cad(&CfdOptions { wall_size: 0.006, fin_size: crate::FinSize::Size(0.006), ..Default::default() }, &g, &atm, M, Path::new("/a"), 4);
        assert_eq!(ew.fin_size, ew.wall_size);
        assert_ne!(mesh_hash(&e), mesh_hash(&ew));
        // RANS: fin_size = wall_size (no refinement), the same parameters as an explicit fin_size = wall_size.
        let r = MeshParams::cad(&CfdOptions::rans(), &g, &atm, M, Path::new("/a"), 4);
        assert_eq!(r.fin_size, r.wall_size);
        let rw = MeshParams::cad(
            &CfdOptions { fin_size: crate::FinSize::Size(crate::config::RANS_DEFAULT_WALL_SIZE), ..CfdOptions::rans() },
            &g,
            &atm,
            M,
            Path::new("/a"),
            4,
        );
        assert_eq!(mesh_hash(&r), mesh_hash(&rw));
        // The fin size field: a Distance + Threshold on the fin faces combined with the wall field by Min, only below
        // wall_size (fin_size = wall_size keeps the single wall field of the background mesh).
        for (name, script) in [("mesh_gmsh.py", SCRIPT), ("mesh_stl.py", crate::stl_mesh::SCRIPT), ("mesh_step.py", crate::step_mesh::SCRIPT)] {
            for key in ["\"Min\", 5", "SizeMin\", hf", "setAsBackgroundMesh(5)", "setAsBackgroundMesh(2)", "h0 * (1.0 - 1e-9)"] {
                if name == "mesh_step.py" && key == "h0 * (1.0 - 1e-9)" {
                    continue; // the caller decides (fin_refine is None at fin_size = wall_size)
                }
                assert!(script.contains(key), "{name}: {key}");
            }
            assert!(script.contains("+ 0.1 * "), "{name}: fin face test");
        }
        // The cad script: the fin faces are found among the wall faces of both the Euler and the RANS surface mesh.
        assert!(SCRIPT.contains("size_field(wall + cap, wall)") && SCRIPT.contains("size_field(wallsurf + cap, wallsurf)"));
        assert!(SCRIPT.contains("fin_refine = bool(fins) and hf < h0 * (1.0 - 1e-9)"));
    }

    #[test]
    fn cad_description_matches_the_geometry() {
        let g = sample_geom();
        let (prof, fins) = cad_description(&g);
        assert_eq!(prof[0], [0.0, 0.0]);
        assert!((prof.last().unwrap()[0] - g.length).abs() < 1e-12);
        assert!(prof.len() < 120, "{}", prof.len());
        let max_r = prof.iter().map(|p| p[1]).fold(0.0, f64::max);
        assert!((max_r - g.ref_radius).abs() < 1e-3 * g.ref_radius);
        let f = fins.unwrap();
        assert_eq!(f.count, 4);
        assert!(f.x_te <= g.length + 1e-12 && f.x_te > f.x_le);
        assert!(f.inner_radius > 0.0 && f.inner_radius <= f.body_radius + 1e-9);
        let (_, none) = cad_description(&Geometry { fins: None, ..g });
        assert!(none.is_none());
    }

    #[test]
    fn simplify_keeps_ends_and_tolerance() {
        let pts: Vec<[f64; 2]> = (0..=100).map(|i| [i as f64 * 0.01, (i as f64 * 0.01).sqrt() * 0.1]).collect();
        let s = simplify(&pts, 1e-4);
        assert_eq!((s[0], *s.last().unwrap()), (pts[0], pts[100]));
        assert!(s.len() < pts.len() && s.len() > 3);
        let line: Vec<[f64; 2]> = (0..10).map(|i| [i as f64, 2.0 * i as f64]).collect();
        assert_eq!(simplify(&line, 1e-9).len(), 2);
    }

    /// Mesh inputs of the default options (and of a few variants) at the sample rocket: the digest of the serialised
    /// parameters (what `params.json` holds) and the mesh hash (parameters and scripts). A change of any of them
    /// invalidates every cached mesh and changes the mesh of an existing configuration; update the values only when
    /// that is intended.
    #[test]
    fn mesh_inputs_of_the_default_options_are_pinned() {
        let g = sample_geom();
        let atm = AtmosphereModel::default().at(0.0);
        let dir = Path::new("/a");
        let digest = |p: &MeshParams| hash_parts(&[serde_json::to_string(p).unwrap().as_bytes()]);
        let cad = |o: &CfdOptions| MeshParams::cad(o, &g, &atm, M, dir, 4);
        let stl_opt = CfdOptions { surface: crate::config::SurfaceKind::Stl, ..Default::default() };
        let mut stl = MeshParams::with_base(&stl_opt, &g, dir, 4, STL_CURVATURE_ELEMENTS, STL_MIN_SIZE_DIVISOR);
        stl.kind = "stl".into();
        stl.domain = "stl_half".into();
        stl.union_hash = "u".into();
        stl.stl_surface = "union_clip.stl".into();
        stl.stl_remesh = "classify".into();
        stl.tail_length = 0.0;
        let cases: Vec<(&str, MeshParams)> = vec![
            ("euler", cad(&CfdOptions::default())),
            ("euler_wall6", cad(&CfdOptions { wall_size: 0.006, ..Default::default() })),
            ("euler_fin_size", cad(&CfdOptions { wall_size: 0.006, fin_size: crate::FinSize::Size(0.003), ..Default::default() })),
            ("rans", cad(&CfdOptions::rans())),
            ("rans_wall3_yplus2", cad(&CfdOptions { wall_size: 0.003, yplus: 2.0, ..CfdOptions::rans() })),
            ("stl", stl),
        ];
        // The parameters, the mesh hash, and the unrounded hash: the stamp the versions before the rounding wrote, which a stored
        // mesh is taken under ([`stored_mesh`]).
        let want = [
            ("euler", "7999c85c7f7528e8", "f41058cb5acc9bd9", "4c4ec9c4982b1f17"),
            ("euler_wall6", "66cd451b6b4f3a14", "d0db2758df1ed655", "df9c4786d90af66b"),
            ("euler_fin_size", "13a6d4b27fb64a45", "1660f850b1588b08", "3fd985f03ffb7718"),
            ("rans", "e01a3e1c12a1b62a", "55199f5251719abf", "842414cf857b023d"),
            ("rans_wall3_yplus2", "eb868958534796c8", "86c8f531b01253e3", "8fb7f1c995565cf7"),
            ("stl", "d3345145954c995a", "14cc01ded6337eab", "9b4c74d33c9c8f47"),
        ];
        assert_eq!(cases.len(), want.len());
        for ((name, p), (wn, wd, wh, wu)) in cases.iter().zip(want) {
            assert_eq!((*name, digest(p).as_str(), mesh_hash(p).as_str(), unrounded_mesh_hash(p).as_str()), (wn, wd, wh, wu), "{name}");
        }
    }

    #[test]
    fn size_factor_scales_every_length_of_the_mesh_and_nothing_else() {
        let g = sample_geom();
        let atm = AtmosphereModel::default().at(0.0);
        let dir = Path::new("/a");
        let t = g.fins.as_ref().unwrap().thickness;
        let base = MeshParams::cad(&CfdOptions::default(), &g, &atm, M, dir, 4);
        for f in [0.5, 0.794, 0.63, 2.0] {
            let o = CfdOptions { size_factor: f, ..Default::default() };
            let p = MeshParams::cad(&o, &g, &atm, M, dir, 4);
            // The sizes: wall, fin (a quarter of the fin thickness, scaled), largest size, growth slope 0.2 f, curvature count / f.
            assert!((p.wall_size / (f * base.wall_size) - 1.0).abs() < 1e-12, "{f}");
            assert!((p.fin_size / (f * t / 4.0) - 1.0).abs() < 1e-12, "{f}");
            assert!((p.max_size / (f * base.max_size) - 1.0).abs() < 1e-12, "{f}");
            assert!(((p.growth - 1.0) / (f * (base.growth - 1.0)) - 1.0).abs() < 1e-12, "{f}");
            assert_eq!(p.curvature_elements, (24.0 / f).round() as usize, "{f}");
            // The size field h(s) = f (wall_size + 0.2 s) reaches the largest size at the same distance, and the smallest size
            // (wall_size over the divisor) scales.
            let dist = |m: &MeshParams| (m.max_size - m.wall_size) / (m.growth - 1.0);
            assert!((dist(&p) / dist(&base) - 1.0).abs() < 1e-12, "{f}");
            assert_eq!(p.min_size_divisor, base.min_size_divisor);
            // The domain and the geometry do not change.
            assert_eq!((p.farfield_radius, p.center_x, p.length, p.tail_length), (base.farfield_radius, base.center_x, base.length, base.tail_length));
            assert_eq!(serde_json::to_string(&p.profile).unwrap(), serde_json::to_string(&base.profile).unwrap());
            assert_eq!(serde_json::to_string(&p.fins).unwrap(), serde_json::to_string(&base.fins).unwrap());
            assert_ne!(mesh_hash(&p), mesh_hash(&base), "{f}");
        }
        // An explicit fin size scales too; the STL surface scales its own curvature count.
        let e = MeshParams::cad(&CfdOptions { fin_size: crate::FinSize::Size(0.0015), size_factor: 0.5, ..Default::default() }, &g, &atm, M, dir, 4);
        assert!((e.fin_size - 0.00075).abs() < 1e-15);
        let s = MeshParams::with_base(&CfdOptions { size_factor: 0.5, ..Default::default() }, &g, dir, 4, STL_CURVATURE_ELEMENTS, STL_MIN_SIZE_DIVISOR);
        assert_eq!((s.curvature_elements, s.min_size_divisor), (24, 5.0));
        // The fin refinement switches on and off at the same place (fin_size < wall_size) on every level.
        for f in [0.5, 1.0, 2.0] {
            let r = MeshParams::cad(&CfdOptions { size_factor: f, ..CfdOptions::rans() }, &g, &atm, M, dir, 4);
            assert_eq!(r.fin_size, r.wall_size, "{f}");
        }
        assert_eq!(scaled_curvature_elements(24, 1.0), 24);
        assert_eq!(scaled_curvature_elements(24, 0.794), 30);
        assert_eq!(scaled_curvature_elements(24, 0.63), 38);
        assert_eq!(scaled_curvature_elements(12, 3.0), 4);
    }

    #[test]
    fn size_factor_keeps_the_layer_thickness_and_refines_its_layers() {
        let g = sample_geom();
        let atm = AtmosphereModel::default().at(0.0);
        let machs = vec![0.8, 2.0];
        // 8 mm: the cap decides the thickness; 2.5 mm: the growth law (no cap).
        for w in [0.008, 0.0025] {
            let o = |f: f64| CfdOptions { size_factor: f, wall_size: w, machs: machs.clone(), ..CfdOptions::rans() };
            let b = bl_params(&o(1.0), &g, &atm, M);
            let mut previous = (b.layers, b.first_height);
            for f in [0.794, 0.63, 0.5] {
                let l = bl_params(&o(f), &g, &atm, M);
                // The total thickness is that of the unscaled layer; the first height scales; the growth ratio is 1.2^f.
                assert_eq!(l.thickness, b.thickness, "{w} {f}");
                assert!((l.first_height / (f * b.first_height) - 1.0).abs() < 1e-12, "{w} {f}");
                assert!((l.ratio.ln() / (f * BL_GROWTH.ln()) - 1.0).abs() < 0.03, "{w} {f}: {}", l.ratio);
                assert!(l.layers > previous.0 && l.first_height < previous.1, "{w} {f}: {} layers", l.layers);
                // The layers add up to the thickness with that ratio.
                let sum = l.first_height * (l.ratio.powi(l.layers as i32) - 1.0) / (l.ratio - 1.0);
                assert!((sum / l.thickness - 1.0).abs() < 1e-9, "{w} {f}");
                // The tetrahedra above start at f times the unscaled size (the last layer of the scaled layer is only about
                // f times the last layer of the unscaled one); the base cap is geometry.
                assert!((l.top_size / (f * b.top_size) - 1.0).abs() < 1e-12, "{w} {f}: {} vs {}", l.top_size, f * b.top_size);
                let last = l.first_height * l.ratio.powi(l.layers as i32 - 1);
                let last_1 = b.first_height * b.ratio.powi(b.layers as i32 - 1);
                assert!((last / (f * last_1) - 1.0).abs() < 0.1, "{w} {f}");
                assert_eq!(l.base_thickness, b.base_thickness);
                assert_eq!(l.corner_smoothing, (2.0 * l.thickness / (f * w)).round() as usize);
                // Each level keeps the retry chain of the unscaled layer.
                assert_eq!(l.retry.as_ref().map(|r| (r.smoothing, r.layers)), b.retry.as_ref().map(|r| (r.smoothing, l.layers)));
                previous = (l.layers, l.first_height);
            }
            // A coarser level has fewer layers, the same thickness.
            let c = bl_params(&o(2.0), &g, &atm, M);
            assert!(c.layers < b.layers && c.thickness == b.thickness && c.first_height > b.first_height);
        }
        // y+ of the first cell follows the level.
        let rans = CfdOptions::rans();
        let y = |f: f64| wall_yplus(&CfdOptions { size_factor: f, ..rans.clone() }, g.length, &atm, M);
        assert!((y(0.5) / y(1.0) - 0.5).abs() < 1e-12);
    }

    #[test]
    fn quality_warnings_follow_the_counts_not_the_single_worst_cell() {
        // Counts of Basic Finner RANS meshes (size_factor 1, 0.794 and an earlier mesh of 0.63 that had more flat cells than the
        // current one): tetrahedra, those below SICN 0.05 / 0.01, smallest SICN, layer-top faces, those above a jump of 100, largest jump.
        let level = |tets, below_05, below_01, sicn, faces, above_100, max| MeshStats {
            bl_layers: 42,
            quality_counts: Some(QualityCounts {
                tets,
                sicn_min: sicn,
                sicn_below_0_05: below_05,
                sicn_below_0_01: below_01,
                bl_top_faces: faces,
                bl_top_ratio_max: max,
                bl_top_ratio_p99_9: 11.0,
                bl_top_faces_above_10: 30,
                bl_top_faces_above_100: above_100,
            }),
            ..Default::default()
        };
        // One sliver in 380 000 tetrahedra and one face in 21 000 do not warn, however small the SICN and large the jump.
        assert!(quality_warnings(&level(380_392, 2, 1, 0.0062, 20_859, 1, 128.0)).is_empty());
        assert!(quality_warnings(&level(768_446, 10, 2, 0.0011, 31_933, 1, 578.0)).is_empty());
        // 33 of 1.5 million and 15 of 50 000 do.
        let m = quality_warnings(&level(1_515_515, 52, 33, 0.0011, 50_277, 15, 465.0));
        assert!(m.len() == 2 && m[0].starts_with("[IY-F514]") && m[0].contains("33 of 1515515") && m[0].contains("0.0011"), "{m:?}");
        assert!(m[1].starts_with("[IY-F515]") && m[1].contains("15 of 50277") && m[1].contains("465"), "{m:?}");
        // Without a prism layer only the tetrahedra are checked; counts that could not be computed raise nothing.
        let mut e = level(1_000_000, 50, 20, 0.004, 0, 0, 0.0);
        e.bl_layers = 0;
        let w = quality_warnings(&e);
        assert!(w.len() == 1 && w[0].starts_with("[IY-F514]"), "{w:?}");
        assert!(quality_warnings(&MeshStats::default()).is_empty());
    }

    #[test]
    fn stats_of_an_older_stamp_load_and_gain_the_level_the_bands_and_the_counts() {
        // A stamp written before the refinement level existed has neither key.
        let old = r#"{"nodes":4,"cells":1,"by_type":{"Tetrahedron 4":1},"quality_sicn_min":0.5,"quality_sicn_mean":0.5,
            "cells_sicn_below_0.05":0,"wall_triangles":1}"#;
        let mut stats: MeshStats = serde_json::from_str(old).unwrap();
        assert!(stats.size_factor == 1.0 && stats.size_bands.is_empty());
        let dir = TempDir::new("record_level");
        let su2 = dir.join("mesh.su2");
        std::fs::write(
            &su2,
            "NDIME= 3\nNELEM= 1\n10 0 1 2 3 0\nNPOIN= 4\n0 0 0 0\n1 0 0 1\n0 1 0 2\n0 0 1 3\nNMARK= 1\nMARKER_TAG= wall\nMARKER_ELEMS= 1\n5 0 1 2\n",
        )
        .unwrap();
        let json = dir.join("mesh_stats.json");
        std::fs::write(&json, old.replace("\"nodes\":4", "\"nodes\":4,\"seconds_mesh\":1.5")).unwrap();
        assert!(record_level(&mut stats, &su2, &json, 0.5, 1.0));
        assert_eq!((stats.size_factor, stats.size_bands.len()), (0.5, 4));
        assert_eq!(stats.size_bands.iter().map(|b| b.cells).sum::<usize>(), 1);
        assert_eq!(stats.quality_counts.as_ref().map(|q| q.tets), Some(1));
        // The statistics file keeps the keys of the mesher and gains the new ones.
        let v: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&json).unwrap()).unwrap();
        assert!(v["seconds_mesh"] == 1.5 && v["size_factor"] == 0.5 && v["size_bands"].as_array().unwrap().len() == 4, "{v}");
        assert!(v["quality_counts"]["tets"] == 1 && v.get("analysis_error").is_none(), "{v}");
        // The record is complete: nothing changes the second time.
        assert!(!record_level(&mut stats, &su2, &json, 0.5, 1.0));
        // A stamp with the bands of the first version but no quality counts gets the counts.
        let mut half = stats.clone();
        half.quality_counts = None;
        assert!(record_level(&mut half, &su2, &json, 0.5, 1.0) && half.quality_counts.is_some());
    }

    #[test]
    fn a_failed_analysis_is_recorded_once_and_not_repeated() {
        let dir = TempDir::new("record_level_failure");
        let json = dir.join("mesh_stats.json");
        std::fs::write(&json, r#"{"nodes":4,"cells":1}"#).unwrap();
        let mut broken = MeshStats::default();
        assert_eq!(broken.size_factor, 1.0);
        assert!(record_level(&mut broken, &dir.join("missing.su2"), &json, 0.794, 1.0));
        assert!(broken.size_factor == 0.794 && broken.size_bands.is_empty() && broken.quality_counts.is_none());
        assert!(broken.analysis_error.as_deref().is_some_and(|e| e.contains("missing.su2")), "{:?}", broken.analysis_error);
        let v: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&json).unwrap()).unwrap();
        assert!(v["analysis_error"].is_string() && v["size_factor"] == 0.794, "{v}");
        // Another use does not try again, even with a readable mesh, and reports no change.
        std::fs::write(
            dir.join("mesh.su2"),
            "NDIME= 3\nNELEM= 1\n10 0 1 2 3 0\nNPOIN= 4\n0 0 0 0\n1 0 0 1\n0 1 0 2\n0 0 1 3\nNMARK= 1\nMARKER_TAG= wall\nMARKER_ELEMS= 1\n5 0 1 2\n",
        )
        .unwrap();
        assert!(!record_level(&mut broken, &dir.join("mesh.su2"), &json, 0.794, 1.0) && broken.size_bands.is_empty());
    }

    /// A stamp of the mesh of `opt` with a mesh file that is not a mesh, as the mesher leaves them.
    fn fake_mesh(dir: &Path, opt: &CfdOptions) -> String {
        let g = sample_geom();
        let atm = AtmosphereModel::default().at(0.0);
        let mesh_dir = dir.join("mesh");
        std::fs::create_dir_all(&mesh_dir).unwrap();
        let hash = mesh_hash(&MeshParams::cad(opt, &g, &atm, M, &mesh_dir, 4));
        std::fs::write(mesh_dir.join("mesh.su2"), "fake").unwrap();
        let band = SizeBand { name: "0..0.01L".into(), from_m: 0.0, to_m: Some(0.016), cells: 1, median_m: Some(1e-3), p90_m: Some(1e-3) };
        let stats = MeshStats { nodes: 7, cells: 9, size_factor: opt.size_factor, size_bands: vec![band], ..Default::default() };
        std::fs::write(mesh_dir.join("mesh.json"), serde_json::to_string(&Stamp { hash: hash.clone(), stats, previous: None }).unwrap()).unwrap();
        hash
    }

    #[test]
    fn levels_in_different_directories_keep_their_own_mesh_and_one_directory_keeps_one() {
        let g = sample_geom();
        let atm = AtmosphereModel::default().at(0.0);
        // No tools: a mesh that is not cached cannot be built here, so a call that returns is a cache hit.
        let level = |f: f64| CfdOptions { size_factor: f, prefix: "/nonexistent-cfd-prefix".into(), ..Default::default() };
        let (a, b) = (TempDir::new("level_a"), TempDir::new("level_b"));
        let (ha, hb) = (fake_mesh(&a, &level(1.0)), fake_mesh(&b, &level(0.794)));
        assert_ne!(ha, hb);
        // Each directory serves its own level from the cache.
        let ra = ensure_mesh(&level(1.0), &g, &atm, M, &a, 4).unwrap();
        let rb = ensure_mesh(&level(0.794), &g, &atm, M, &b, 4).unwrap();
        assert!(ra.cached && rb.cached && ra.hash == ha && rb.hash == hb);
        assert_eq!((ra.stats.nodes, ra.stats.size_factor, rb.stats.size_factor), (7, 1.0, 0.794));
        // The same directory with another size factor does not reuse the mesh: the stamp is of another hash.
        let stored = |f: f64| {
            let p = MeshParams::cad(&level(f), &g, &atm, M, &a.join("mesh"), 4);
            stored_mesh(&a.join("mesh"), &p, &mesh_hash(&p))
        };
        assert!(stored(1.0).is_some());
        for f in [0.794, 0.63, 2.0] {
            assert!(stored(f).is_none(), "{f}");
        }
        // A missing mesh file is not served either.
        std::fs::remove_file(a.join("mesh/mesh.su2")).unwrap();
        assert!(stored(1.0).is_none());
        // The working directory is below the output directory: two output directories never share one (a relative
        // workdir); an absolute workdir is shared by every run that names it.
        let o = CfdOptions::default();
        assert_ne!(crate::work_dir(&o, Path::new("/out_a")), crate::work_dir(&o, Path::new("/out_b")));
        let abs = CfdOptions { workdir: "/scratch/shared".into(), ..CfdOptions::default() };
        assert_eq!(crate::work_dir(&abs, Path::new("/out_a")), crate::work_dir(&abs, Path::new("/out_b")));
    }

    /// `p` with the radius of its second profile point set to `r`.
    fn with_radius(p: &MeshParams, r: f64) -> MeshParams {
        let mut q = p.clone();
        q.profile[1][1] = r;
        q
    }

    #[test]
    fn the_mesh_hash_does_not_see_the_last_digits_of_the_geometry() {
        // The radius of one profile point of a real rocket as two machines extracted it, 6.9e-18 m apart (the last bit): one mesh,
        // for the rebuilt geometry and for the STL surface alike.
        let atm = AtmosphereModel::default().at(0.0);
        let p = MeshParams::cad(&CfdOptions::rans(), &sample_geom(), &atm, M, Path::new("/w"), 4);
        let (a, b) = (with_radius(&p, 0.036203041591608545), with_radius(&p, 0.03620304159160855));
        assert_ne!(a.profile[1][1].to_bits(), b.profile[1][1].to_bits());
        assert_eq!(mesh_hash(&a), mesh_hash(&b));
        let stl = |q: &MeshParams| MeshParams { kind: "stl".into(), union_hash: "u".into(), ..q.clone() };
        assert_eq!(mesh_hash(&stl(&a)), mesh_hash(&stl(&b)));
        // A difference in the tenth digit is another geometry.
        assert_ne!(mesh_hash(&a), mesh_hash(&with_radius(&p, 0.03620304159)));
        // The parameters the mesher reads keep every digit.
        assert!(serde_json::to_string(&a).unwrap().contains("0.036203041591608545"));
    }

    #[test]
    fn a_mesh_stamped_with_the_unrounded_hash_is_taken_when_its_parameters_agree_and_is_stamped_again() {
        let g = sample_geom();
        let atm = AtmosphereModel::default().at(0.0);
        // No tools: a mesh that is not taken from the directory cannot be built here, so a call that returns took it.
        let opt = CfdOptions { prefix: "/nonexistent-cfd-prefix".into(), ..CfdOptions::rans() };
        let work = TempDir::new("unrounded_stamp");
        let plan = plan_mesh(&opt, &g, &atm, M, &work, 4);
        std::fs::create_dir_all(&plan.dir).unwrap();
        std::fs::write(plan.su2(), "fake").unwrap();
        // The hash the parameters had when the numbers entered it as they are.
        let unrounded = |p: &MeshParams| {
            let mut q = p.clone();
            q.out_su2.clear();
            q.stats_json.clear();
            q.threads = 0;
            hash_parts(&[serde_json::to_string(&q).unwrap().as_bytes(), SCRIPT.as_bytes(), WRITER.as_bytes(), BL_LAYER.as_bytes()])
        };
        let band = SizeBand { name: "0..0.01L".into(), from_m: 0.0, to_m: Some(0.016), cells: 1, median_m: Some(1e-3), p90_m: Some(1e-3) };
        let stats = MeshStats { nodes: 7, cells: 9, size_bands: vec![band], ..Default::default() };
        let stamp = |hash: &str| {
            std::fs::write(plan.dir.join("mesh.json"), format!(r#"{{"hash":"{hash}","stats":{}}}"#, serde_json::to_string(&stats).unwrap())).unwrap()
        };
        let store = |p: &MeshParams| std::fs::write(plan.dir.join("params.json"), serde_json::to_string_pretty(p).unwrap()).unwrap();
        // Made on another machine: one number of its parameters differs in the last bit, and its stamp is the unrounded hash
        // of those parameters.
        let there = with_radius(&plan.params, f64::from_bits(plan.params.profile[1][1].to_bits() + 1));
        store(&there);
        stamp(&unrounded(&there));
        let r = ensure_mesh(&opt, &g, &atm, M, &work, 4).expect("the mesh of the other machine is taken");
        assert!(r.cached && r.hash == plan.hash && r.stats.nodes == 7);
        assert_eq!(r.previous.as_deref(), Some(unrounded(&there).as_str()));
        // Stamped again with the rounded hash, the unrounded one kept: the cases recorded under it are found by the next run too,
        // also when this run is cut short before it records them again.
        let st: Stamp = serde_json::from_str(&std::fs::read_to_string(plan.dir.join("mesh.json")).unwrap()).unwrap();
        assert_eq!((st.hash.as_str(), st.previous.as_deref()), (plan.hash.as_str(), Some(unrounded(&there).as_str())));
        let again = ensure_mesh(&opt, &g, &atm, M, &work, 4).unwrap();
        assert!(again.cached && again.previous == r.previous);
        // Stored parameters that differ in the tenth digit are another mesh: not taken (and the build fails without tools).
        let other = with_radius(&plan.params, plan.params.profile[1][1] * (1.0 + 1e-9));
        store(&other);
        stamp(&unrounded(&other));
        assert!(ensure_mesh(&opt, &g, &atm, M, &work, 4).is_err());
        // A stamp that is not of the stored parameters is not taken either.
        store(&there);
        stamp("0123456789abcdef");
        assert!(ensure_mesh(&opt, &g, &atm, M, &work, 4).is_err());
        // On the machine that made it the unrounded hash of the parameters of the run is the stamp, with or without params.json.
        std::fs::remove_file(plan.dir.join("params.json")).unwrap();
        stamp(&unrounded(&plan.params));
        let here = ensure_mesh(&opt, &g, &atm, M, &work, 4).unwrap();
        assert!(here.cached && here.previous == Some(unrounded(&plan.params)));
    }

    #[test]
    fn layer_ratio_solves_the_geometric_sum() {
        for (h, n, t) in [(1e-6, 40, 5e-3), (3e-7, 66, 5.56e-3), (1e-5, 8, 4e-4)] {
            let r = layer_ratio(h, n, t);
            let sum = h * (r.powi(n as i32) - 1.0) / (r - 1.0);
            assert!((sum / t - 1.0).abs() < 1e-9 && r > 1.0 && r < 2.0, "{h} {n} {t}: {r}");
        }
        assert_eq!(layer_ratio(1e-3, 3, 2e-3), 1.0);
    }

    #[test]
    fn the_rebuilt_geometry_gets_the_wake_box_only_when_asked_for_and_applicable() {
        let mut g = sample_geom();
        g.base_radius = g.ref_radius;
        let atm = AtmosphereModel::default().at(0.0);
        let rans = CfdOptions::rans();
        let plain = MeshParams::cad(&rans, &g, &atm, M, Path::new("/w"), 4);
        // Without the key: no box, no key in params.json, and the hash of the scripts as they are.
        assert!(plain.wake.is_none() && !serde_json::to_string(&plain).unwrap().contains("\"wake\""));
        let mut q = plain.clone();
        q.out_su2.clear();
        q.stats_json.clear();
        q.threads = 0;
        let today = hash_parts(&[crate::case::hash_json(&q).as_bytes(), SCRIPT.as_bytes(), WRITER.as_bytes(), BL_LAYER.as_bytes()]);
        assert_eq!(mesh_hash(&plain), today);
        assert_eq!(wake_record(&rans, &g, None, None), None);
        // With the key: the box of the layer of the Mach number, another hash, the applied record.
        let on = CfdOptions { wake_refinement: true, ..rans.clone() };
        let boxed = MeshParams::cad(&on, &g, &atm, M, Path::new("/w"), 4);
        let w = boxed.wake.as_ref().unwrap();
        assert_eq!(w, &crate::wake_box::request(&g, boxed.bl.as_ref().unwrap(), boxed.wall_size, boxed.growth));
        assert_ne!(mesh_hash(&boxed), today);
        assert_eq!(mesh_hash(&MeshParams { wake: None, ..boxed.clone() }), today);
        assert!(wake_record(&on, &g, None, Some(w)).is_some_and(|r| r.is_applied()));
        // A base below 60 % of the reference radius: no box, the parameters and the hash of the mesh without the key, the
        // record says why.
        let mut narrow = g.clone();
        narrow.base_radius = 0.5 * g.ref_radius;
        let n = MeshParams::cad(&on, &narrow, &atm, M, Path::new("/w"), 4);
        assert!(n.wake.is_none() && mesh_hash(&n) == mesh_hash(&MeshParams::cad(&rans, &narrow, &atm, M, Path::new("/w"), 4)));
        let r = wake_record(&on, &narrow, None, None).unwrap();
        assert!(!r.is_applied() && r.reason.as_deref().is_some_and(|why| why.contains("60 %")), "{r:?}");
        // Euler: never a box (the key is refused there).
        assert!(MeshParams::cad(&CfdOptions { wake_refinement: true, ..Default::default() }, &g, &atm, M, Path::new("/w"), 4).wake.is_none());
    }

    #[test]
    fn hash_changes_with_settings_not_paths() {
        let o = CfdOptions::default();
        let g = sample_geom();
        let a = MeshParams::new(&o, &g, Path::new("/a"), 4);
        let b = MeshParams::new(&o, &g, Path::new("/b"), 4);
        assert_eq!(mesh_hash(&a), mesh_hash(&b));
        let c = MeshParams::new(&CfdOptions { wall_size: 0.01, ..o.clone() }, &g, Path::new("/a"), 4);
        assert_ne!(mesh_hash(&a), mesh_hash(&c));
        let d = MeshParams::new(&CfdOptions { symmetry: false, ..o.clone() }, &g, Path::new("/a"), 4);
        assert_ne!(mesh_hash(&a), mesh_hash(&d));
        assert_eq!((a.domain.as_str(), d.domain.as_str(), d.y_mirror), ("half", "full_mirror", true));
        // A layout that is not symmetric about y = 0 gets the box farfield.
        let e = MeshParams::new(&CfdOptions { symmetry: false, fin_roll_deg: 10.0, ..o.clone() }, &g, Path::new("/a"), 4);
        assert_eq!((e.domain.as_str(), e.y_mirror), ("full_box", false));
        assert_ne!(mesh_hash(&d), mesh_hash(&e));
        // The STL kind, its union and the remesh switch are part of the hash.
        let mut s1 = a.clone();
        s1.kind = "stl".into();
        let mut s2 = s1.clone();
        s2.union_hash = "u".into();
        let mut s3 = s1.clone();
        s3.stl_remesh = "classify".into();
        assert!(mesh_hash(&s1) != mesh_hash(&a) && mesh_hash(&s1) != mesh_hash(&s2) && mesh_hash(&s1) != mesh_hash(&s3));
        // The chosen STL symmetry (domain, mirror steps) is part of the hash.
        let mut q1 = s1.clone();
        q1.domain = "stl_quarter_half".into();
        q1.symmetry = true;
        q1.z_mirror = true;
        let mut q2 = q1.clone();
        q2.symmetry = false;
        q2.y_mirror = true;
        q2.domain = "stl_quarter_full".into();
        let mut h1 = q1.clone();
        h1.z_mirror = false;
        h1.domain = "stl_half".into();
        let hashes = [&s1, &q1, &q2, &h1].map(mesh_hash);
        for i in 0..4 {
            for j in 0..i {
                assert_ne!(hashes[i], hashes[j], "{i} {j}");
            }
        }
        let mut g2 = g.clone();
        g2.fins.as_mut().unwrap().span *= 1.1;
        assert_ne!(mesh_hash(&a), mesh_hash(&MeshParams::new(&o, &g2, Path::new("/a"), 4)));
    }
}
