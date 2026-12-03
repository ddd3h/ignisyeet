// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! CAD B-rep surface (`surface = "step"`): the user's STEP, IGES or BREP model with every detail (launch lugs, rail
//! buttons, camera pods, nozzle, asymmetric parts) as the exact, smooth CFD wall.
//!
//! # Pipeline
//!
//! 1. **Unit.** OpenCASCADE converts the lengths of a STEP or IGES file to metres from the unit the file declares
//!    (`Geometry.OCCTargetUnit = "M"`); a BREP file has no unit and is read as metres. `step_unit` overrides the
//!    declared unit: the shape is scaled by `step_unit / declared unit` ([`file_unit_metres`] reads the declaration).
//! 2. **Prepare** (`mesh_step.py`, mode `prepare`, cached by [`prepare_hash`]): import, sewing of a file without a solid,
//!    fusion of several solids into one (internal faces disappear; disjoint solids are kept and reported), the
//!    transform to the CFD frame that the STL gets ([`cfd_affine`], the map of [`crate::surface::to_cfd_frame`]), a
//!    tessellation of the shape, the faces with their type, area, centroid and normal, the smallest feature and the
//!    mirror checks about `y = 0` and `z = 0`. Shape healing (degenerated edges, small edges and faces) is applied only
//!    when the surface mesher fails on the imported faces: on a valid solid of revolution the healing removes the
//!    degenerated apex edge, after which gmsh cannot mesh the surface ("the 1D mesh seems not to be forming a closed
//!    loop").
//! 3. **Registration** ([`register`]): the STEP must describe the same rocket as `rocket.stl`, from which the geometry of
//!    the flight model comes. The STL (in the CFD frame) is sampled and every sample must lie on the STEP surface:
//!    the largest distance must not exceed `max(2 wall_size, 1 % of the length)` ([`registration_threshold`]). Samples
//!    inside the STEP solid and deeper than the detail threshold are buried STL shells (fins modelled as closed boxes
//!    reaching into the body) and are left out. The bounding box of the STL must lie in that of the STEP within 1 %
//!    of the length, the nose tips must coincide, and the STEP may be at most 25 % larger per axis (its own details
//!    only). Anything else fails with the measured offsets and the likely cause: the unit, a different orientation or
//!    a different revision of the CAD model. Regions of the STEP farther than [`detail_threshold`] from the STL are
//!    its own details (allowed, counted in the report).
//! 4. **Symmetry**: the mirror checks of the shape (interior surface nodes of the tessellation lie exactly on the
//!    B-rep; their mirror images must lie on a face of the shape within [`crate::symmetry::SYMMETRY_TOL`] of the length,
//!    measured with the exact closest point on the face) go through [`crate::symmetry::decide`] with
//!    `shape_symmetry`: both planes give the quarter (Euler with `z_mirror_mesh`), `y = 0` the half, otherwise the full
//!    domain. RANS never uses the quarter. A lug or a rail button off the pitch plane makes the shape asymmetric: the
//!    full domain costs about twice the cells of the half domain and solves `+-alpha` and `+-beta`.
//! 5. **Base**: Euler needs `base_treatment` as for the STL: `fairing` fuses an exact OpenCASCADE cone (to a point
//!    `tail_fairing` base radii behind the base, cut at 10 % of the base radius like the STL fairing) behind the largest
//!    flat base face, `flat` keeps the shape. The marker `base` holds the faces of the base rule ([`is_base_face`], the
//!    rule of the STL surface), `wall` every other face of the shape.
//! 6. **Mesh** (`mesh_step.py`, mode `mesh`): Euler cuts the solid from the farfield (half or quarter ball, or a box for
//!    the full domain) and fills it with tetrahedra graded from the wall: size `wall_size` on the wall (Distance +
//!    Threshold), curvature refinement ([`CURVATURE_ELEMENTS`] per circle) and the smallest size
//!    `clamp(smallest feature / 4, wall_size / 8, wall_size)` ([`min_size`]), so a 6 mm lug gets several cells across.
//!    RANS builds the prism layer with `bl_layer.py` (the layer law of [`crate::mesh::bl_params`]: thickness cap, base
//!    columns, tetrahedra from `top_size`) on the half or full wall; it is accepted only if it passes the validity check of `su2_writer.py`. CAD edges are not
//!    blunted (unlike the fin edges of the rebuilt geometry): a layer that stays invalid after the retry is an error
//!    that suggests Euler or slightly rounded edges in the CAD model.
//!
//! The mesh hash contains the bytes of the CAD file, every parameter of both modes and the scripts (`mesh_step.py`,
//! `bl_layer.py`, `su2_writer.py`).
//!
//! # Files written for `surface = "step"` (below `<workdir>/mesh/`)
//!
//! The import files below are shared by all Mach numbers. The mesh itself (`mesh.su2`, `mesh_stats.json`, `params.json`,
//! `mesh.json`, `mesh.log`) is in `<workdir>/mesh/` for Euler and, for RANS, in `<workdir>/mesh-M<mach>/` of each Mach
//! number: the prism layer follows the freestream of the Mach number ([`crate::mesh::bl_params`]).
//!
//! * `step_prepared.brep`: the unit-converted solid in the CFD frame, with the cone fused for Euler `"fairing"`
//!   (OpenCASCADE BREP, metres); the volume mesh is made from it.
//! * `step_surface.stl`: its triangulation (binary STL grouped by face, CFD frame, metres), used by the registration.
//! * `step_report.json`: `solids_in_file`, `faces_in_file`, `notes` (sewing, healing, fusion), `solids`, `volume`,
//!   `area`, `bbox`, `faces` (per face `tag`, `type`, `area`, `centroid`, `normal`, `planar`, `width` = `2A/P` (m),
//!   `bbox`, `base`), `face_triangles`, `smallest_face_width` and `smallest_face`, `smallest_edge` and
//!   `smallest_edge_tag`, `symmetry_y` and `symmetry_z` (the mirror check per plane), `fairing` (position and size of
//!   the cone, or the reason `error` it could not be added), `seconds` and `seconds_symmetry` (s).
//! * `step_prepare.json`, `prepare_params.json`, `prepare.log`: hash of the prepare stage, its parameters and log; the
//!   same hash skips the stage.
//! * `step_quarter_failed.json`: the hash of the prepared shape when the quarter domain could not be cut; the same
//!   shape then meshes the half domain from the start.
//! * `step_half_failed.json`: the same for the half domain (the full domain is meshed from the start; the shape symmetry
//!   in effect stays, so both signs of the angles are solved in the full SU2 domain).
//!
//! `ignisyeet cfd-check <config> --mesh` prints after the mesh statistics a report starting with
//! `CAD surface (surface = "step", base treatment: ...):` with the lines `file`, `shape`, `details`, `domain` (two
//! symmetry lines included), `base`, and four registration lines, possibly followed by `note:` and `warning:` lines;
//! the values equal `step` in `cfd_report.json`. Example of the report (values omitted):
//!
//! ```text
//! file        .../sample_rocket.step (step, unit declared 0.001 m, step_unit auto, scale 1)
//! shape       1 solid(s) in the file, 1 after fusion; ... faces (... base), area ... m^2, volume ... m^3
//! details     3 STEP-only region(s), ... m^2; smallest face width ... m -> smallest mesh size ... m
//! domain      full: shape symmetry none (requested auto), full mesh: auto: not symmetric (y = 0: ...; z = 0: ...)
//! base        fairing {...}
//! registration  STL -> STEP surface: max ... m at (...), p99 ... m, rms ... m (... samples, allowed ... m)
//! ```

use crate::case::hash_parts;
use crate::config::{BaseTreatment, CfdOptions, FlowModel, StepUnit};
use crate::fidelity::{self, Distances};
use crate::mesh::{self, run_python, BlParams, MeshResult, MeshStats};
use crate::symmetry::{self, PlaneCheck, SymmetryDecision};
use crate::tip_edges;
use crate::tools;
use crate::wake_box;
use aero::atmosphere::Atmosphere;
use anyhow::{bail, Context, Result};
use geom::stl::Triangle;
use geom::{Geometry, Vec3};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::path::Path;

pub const SCRIPT: &str = include_str!("mesh_step.py");

/// Curvature refinement of the wall: elements per full circle (`Mesh.MeshSizeFromCurvature`) of the unscaled mesh.
pub const CURVATURE_ELEMENTS: usize = mesh::CURVATURE_ELEMENTS;
/// The smallest feature of the shape gets this many cells across (see [`min_size`]).
pub const FEATURE_CELLS: f64 = 4.0;
/// Lower bound of the smallest mesh size in wall sizes.
pub const MIN_SIZE_DIVISOR: f64 = mesh::MIN_SIZE_DIVISOR;
/// Interior surface points mirrored per symmetry plane.
pub const SYMMETRY_POINTS: usize = 6000;
/// Sample points of the STL in the registration.
pub const REGISTRATION_SAMPLES: usize = 40_000;
/// STEP bounding box: tolerance (fraction of the length) and largest growth per axis over the STL's (its own details).
pub const BBOX_TOLERANCE: f64 = 0.01;
pub const BBOX_GROWTH: f64 = 0.25;

/// The CFD-frame transform of [`crate::surface::to_cfd_frame`] as an affine map `p = M v + t` of a point `v` in metres
/// (the STL coordinates after `stl_scale`): the 12 entries of the first three rows of the 4x4 matrix, row by row (the
/// form of `gmsh.model.occ.affineTransform`).
pub fn cfd_affine(geom: &Geometry) -> [f64; 12] {
    let [ex, ey, ez] = geom.frame.body_basis();
    let a = Vec3::new(geom.frame.axis_point[0], geom.frame.axis_point[1], geom.frame.axis_point[2]);
    let off = geom.frame.nose_offset;
    // x = -(ex . (v - a) + off), y = ey . (v - a), z = -(ez . (v - a)).
    let rows = [(ex * -1.0, ex.dot(a) - off), (ey, -ey.dot(a)), (ez * -1.0, ez.dot(a))];
    let mut m = [0.0; 12];
    for (i, (r, t)) in rows.iter().enumerate() {
        m[4 * i..4 * i + 4].copy_from_slice(&[r.x, r.y, r.z, *t]);
    }
    m
}

/// The base rule of the STL surface ([`crate::surface::split_base`]) for a face of the B-rep: base when its centroid
/// lies aft of the base plane `x = length` by more than `tol` (tail fairing, protruding nozzle), or within `tol` of it
/// and the face is planar with `|n_x| > 0.9` (flat base, fin trailing edges flush with the base). `mesh_step.py`
/// applies the same rule (`is_base`).
pub fn is_base_face(centroid_x: f64, planar: bool, normal_x: f64, length: f64, tol: f64) -> bool {
    centroid_x > length + tol || ((centroid_x - length).abs() <= tol && planar && normal_x.abs() > 0.9)
}

/// The smallest mesh size of the unscaled mesh: a quarter of the smallest feature (so it gets [`FEATURE_CELLS`] cells
/// across), at most `wall_size` and at least `wall_size / MIN_SIZE_DIVISOR`. On the level of `size_factor` it is this
/// value times the factor ([`CfdOptions::level_length`]).
pub fn min_size(smallest_feature: f64, wall_size: f64) -> f64 {
    let f = if smallest_feature.is_finite() && smallest_feature > 0.0 { smallest_feature / FEATURE_CELLS } else { wall_size };
    f.clamp(wall_size / MIN_SIZE_DIVISOR, wall_size)
}

/// Largest allowed distance of the STL from the STEP surface: `max(2 wall_size, 1 % of the length)`. `wall_size` is the
/// one of the options, not scaled by `size_factor`, so that every level passes or fails the same gate.
pub fn registration_threshold(wall_size: f64, length: f64) -> f64 {
    (2.0 * wall_size).max(0.01 * length)
}

/// Distance from the STL beyond which a part of the STEP surface counts as its own detail: `max(wall_size, 0.2 % of the
/// length)`; also the depth below which STL samples inside the STEP solid count as buried shells.
pub fn detail_threshold(wall_size: f64, length: f64) -> f64 {
    wall_size.max(0.002 * length)
}

/// Format of a CAD file from its extension (`step`, `iges` or `brep`), `None` for anything else.
pub fn cad_format(path: &Path) -> Option<&'static str> {
    match path.extension()?.to_str()?.to_ascii_lowercase().as_str() {
        "step" | "stp" => Some("step"),
        "iges" | "igs" => Some("iges"),
        "brep" | "brp" => Some("brep"),
        _ => None,
    }
}

/// Metres per length unit declared by a STEP (`LENGTH_UNIT`: an `SI_UNIT` with its prefix or a
/// `CONVERSION_BASED_UNIT` such as `'INCH'`) or IGES file (units flag, parameter 14 of the global section). `None` when
/// the file declares none (always for BREP).
pub fn file_unit_metres(format: &str, bytes: &[u8]) -> Option<f64> {
    let text = String::from_utf8_lossy(bytes);
    match format {
        "step" => step_unit_metres(&text),
        "iges" => iges_unit_metres(&text),
        _ => None,
    }
}

fn step_unit_metres(text: &str) -> Option<f64> {
    let mut si = None;
    for ent in text.split(';') {
        let e: String = ent.chars().filter(|c| !c.is_whitespace()).collect::<String>().to_ascii_uppercase();
        if !e.contains("LENGTH_UNIT") {
            continue;
        }
        if let Some(i) = e.find("CONVERSION_BASED_UNIT('") {
            let name = e[i + 23..].split('\'').next().unwrap_or("");
            let m = match name {
                "INCH" | "IN" => Some(0.0254),
                "FOOT" | "FT" => Some(0.3048),
                "MILLIMETRE" | "MILLIMETER" | "MM" => Some(0.001),
                "CENTIMETRE" | "CENTIMETER" | "CM" => Some(0.01),
                "METRE" | "METER" | "M" => Some(1.0),
                _ => None,
            };
            if m.is_some() {
                return m;
            }
        } else if let Some(i) = e.find("SI_UNIT(") {
            let args = e[i + 8..].split(')').next().unwrap_or("");
            let mut it = args.split(',');
            let (prefix, unit) = (it.next().unwrap_or(""), it.next().unwrap_or(""));
            if unit != ".METRE." {
                continue;
            }
            si = si.or(match prefix {
                "$" => Some(1.0),
                ".KILO." => Some(1e3),
                ".DECI." => Some(0.1),
                ".CENTI." => Some(0.01),
                ".MILLI." => Some(1e-3),
                ".MICRO." => Some(1e-6),
                _ => None,
            });
        }
    }
    si
}

fn iges_unit_metres(text: &str) -> Option<f64> {
    // Global section: the lines with `G` in column 73, columns 1..72 concatenated.
    let g: String = text.lines().filter(|l| l.len() >= 73 && l.as_bytes()[72] == b'G').map(|l| &l[..72]).collect();
    let b = g.as_bytes();
    // Parameter delimiter: parameter 1 (`1Hx`), default `,`.
    let delim = if b.len() >= 3 && b[0] == b'1' && b[1] == b'H' { b[2] } else { b',' };
    let mut params: Vec<String> = Vec::new();
    let mut i = 0;
    let mut cur = String::new();
    while i < b.len() {
        let c = b[i];
        // Hollerith string nH...: copy n characters verbatim.
        if c.is_ascii_digit() && cur.chars().all(|x| x.is_ascii_digit()) {
            let mut j = i;
            while j < b.len() && b[j].is_ascii_digit() {
                j += 1;
            }
            if j < b.len() && b[j] == b'H' && cur.is_empty() {
                let n: usize = std::str::from_utf8(&b[i..j]).ok()?.parse().ok()?;
                let end = (j + 1 + n).min(b.len());
                cur.push_str(std::str::from_utf8(&b[j + 1..end]).unwrap_or(""));
                i = end;
                continue;
            }
        }
        if c == delim || c == b';' {
            params.push(std::mem::take(&mut cur));
            if c == b';' {
                break;
            }
        } else {
            cur.push(c as char);
        }
        i += 1;
    }
    let flag: i32 = params.get(13)?.trim().parse().ok()?;
    match flag {
        1 => Some(0.0254),
        2 => Some(0.001),
        4 => Some(0.3048),
        5 => Some(1609.344),
        6 => Some(1.0),
        7 => Some(1000.0),
        8 => Some(2.54e-5),
        9 => Some(1e-6),
        10 => Some(0.01),
        11 => Some(2.54e-8),
        _ => None,
    }
}

/// Scale applied after the import (see the module documentation): 1 for `auto`, else `step_unit / declared unit` (the
/// declared unit is 1 m for a BREP file).
pub fn unit_scale(unit: StepUnit, format: &str, declared: Option<f64>, file: &Path) -> Result<f64> {
    unit_scale_for(unit, format, declared, file, "[IY-F070] aero.cfd.step_unit")
}

/// [`unit_scale`] for the key `key` (with its code, `[IY-Xnnn] section.key`) that holds the unit.
pub fn unit_scale_for(unit: StepUnit, format: &str, declared: Option<f64>, file: &Path, key: &str) -> Result<f64> {
    let Some(want) = unit.metres() else { return Ok(1.0) };
    match (format, declared) {
        (_, Some(d)) => Ok(want / d),
        ("brep", None) => Ok(want),
        _ => {
            let name = key.rsplit('.').next().unwrap_or(key);
            bail!(
                "{key} = \"{}\": the length unit of {} cannot be read from the file, so it cannot be overridden; use {name} = \"auto\"",
                format!("{unit:?}").to_lowercase(),
                file.display()
            )
        }
    }
}

// ---- registration -------------------------------------------------------------------------------------------------

fn bbox(tris: &[Triangle]) -> [f64; 6] {
    let mut b = [f64::INFINITY, f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY];
    for v in tris.iter().flatten() {
        for (k, c) in [v.x, v.y, v.z].into_iter().enumerate() {
            b[k] = b[k].min(c);
            b[k + 3] = b[k + 3].max(c);
        }
    }
    b
}

/// Ray-parity inside test of points against a closed surface (rays along +x, triangles binned in the y-z plane).
struct InsideTest<'a> {
    tris: &'a [Triangle],
    lo: [f64; 2],
    cell: f64,
    n: [usize; 2],
    bins: Vec<Vec<u32>>,
    jitter: [f64; 2],
}

impl<'a> InsideTest<'a> {
    fn new(tris: &'a [Triangle]) -> Self {
        let b = bbox(tris);
        let ext = (b[4] - b[1]).max(b[5] - b[2]).max(1e-12);
        let nc = ((tris.len() as f64 / 4.0).sqrt().ceil() as usize).clamp(1, 512);
        let cell = ext / nc as f64 * 1.0001;
        let n = [(((b[4] - b[1]) / cell).ceil() as usize).max(1), (((b[5] - b[2]) / cell).ceil() as usize).max(1)];
        let mut bins = vec![Vec::new(); n[0] * n[1]];
        let idx = |v: f64, lo: f64, n: usize| (((v - lo) / cell).floor().max(0.0) as usize).min(n - 1);
        for (k, t) in tris.iter().enumerate() {
            let (ylo, yhi) = (t[0].y.min(t[1].y).min(t[2].y), t[0].y.max(t[1].y).max(t[2].y));
            let (zlo, zhi) = (t[0].z.min(t[1].z).min(t[2].z), t[0].z.max(t[1].z).max(t[2].z));
            for i in idx(ylo, b[1], n[0])..=idx(yhi, b[1], n[0]) {
                for j in idx(zlo, b[2], n[1])..=idx(zhi, b[2], n[1]) {
                    bins[i * n[1] + j].push(k as u32);
                }
            }
        }
        // An irrational offset keeps the rays off the edges and vertices of a regular tessellation.
        let jitter = [1.234_567e-7 * ext, 2.718_281e-7 * ext];
        Self { tris, lo: [b[1], b[2]], cell, n, bins, jitter }
    }

    fn inside(&self, p: Vec3) -> bool {
        let (y, z) = (p.y + self.jitter[0], p.z + self.jitter[1]);
        let (fi, fj) = ((y - self.lo[0]) / self.cell, (z - self.lo[1]) / self.cell);
        if fi < 0.0 || fj < 0.0 || fi >= self.n[0] as f64 || fj >= self.n[1] as f64 {
            return false;
        }
        let mut crossings = 0;
        for &k in &self.bins[fi as usize * self.n[1] + fj as usize] {
            let t = &self.tris[k as usize];
            // Barycentric coordinates of (y, z) in the projected triangle.
            let (y0, z0, y1, z1, y2, z2) = (t[0].y, t[0].z, t[1].y, t[1].z, t[2].y, t[2].z);
            let d = (y1 - y0) * (z2 - z0) - (y2 - y0) * (z1 - z0);
            if d.abs() < 1e-300 {
                continue;
            }
            let a = ((y1 - y) * (z2 - z) - (y2 - y) * (z1 - z)) / d;
            let b = ((y2 - y) * (z0 - z) - (y0 - y) * (z2 - z)) / d;
            let c = 1.0 - a - b;
            if a < 0.0 || b < 0.0 || c < 0.0 {
                continue;
            }
            if a * t[0].x + b * t[1].x + c * t[2].x > p.x {
                crossings += 1;
            }
        }
        crossings % 2 == 1
    }
}

/// Comparison of the STEP tessellation with the STL, both in the CFD frame (see the module documentation).
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct Registration {
    /// Allowed largest distance of the STL from the STEP surface \[m\] ([`registration_threshold`]).
    pub threshold: f64,
    /// [`detail_threshold`] \[m\].
    pub detail_threshold: f64,
    /// STL samples -> STEP surface, without the buried ones.
    pub stl_to_step: Distances,
    /// Fraction of the STL samples inside the STEP solid and deeper than the detail threshold (buried shells).
    pub stl_buried_fraction: f64,
    /// STEP triangle centroids -> STL surface.
    pub step_to_stl: Distances,
    /// Connected regions of the STEP surface farther than the detail threshold from the STL (its own details) and
    /// their area [m^2].
    pub step_only_regions: usize,
    pub step_only_area: f64,
    /// Bounding boxes `[xmin, ymin, zmin, xmax, ymax, zmax]` \[m\] and `STEP - STL`.
    pub stl_bbox: [f64; 6],
    pub step_bbox: [f64; 6],
    pub bbox_offsets: [f64; 6],
    /// Why the STEP does not match (empty when it does).
    pub problems: Vec<String>,
    /// Likely cause of a mismatch.
    pub hint: Option<String>,
}

impl Registration {
    pub fn ok(&self) -> bool {
        self.problems.is_empty()
    }

    /// Text for `cfd-check --mesh` and the error.
    pub fn summary(&self) -> String {
        let b = |x: &[f64; 6]| format!("x {:.4}..{:.4} y {:.4}..{:.4} z {:.4}..{:.4}", x[0], x[3], x[1], x[4], x[2], x[5]);
        if self.stl_to_step.samples == 0 {
            let o = &self.bbox_offsets;
            return format!(
                "registration  distances not measured (the bounding boxes differ)\n  bounding box [m]: STL  {}\n                    STEP {}\n  \
                 offsets STEP - STL [m]: min ({:+.4}, {:+.4}, {:+.4}), max ({:+.4}, {:+.4}, {:+.4})",
                b(&self.stl_bbox),
                b(&self.step_bbox),
                o[0],
                o[1],
                o[2],
                o[3],
                o[4],
                o[5]
            );
        }
        format!(
            "registration  STL -> STEP surface: max {:.3e} m at ({:.3}, {:.3}, {:.3}), p99 {:.3e} m, rms {:.3e} m ({} samples, allowed {:.3e} m; {:.1} % of the samples buried inside the STEP solid)\n  \
             STEP -> STL: max {:.3e} m, p99 {:.3e} m; {} STEP-only region(s) farther than {:.3e} m from the STL, {:.3e} m^2\n  \
             bounding box [m]: STL  {}\n                    STEP {}\n  \
             offsets STEP - STL [m]: min ({:+.4}, {:+.4}, {:+.4}), max ({:+.4}, {:+.4}, {:+.4})",
            self.stl_to_step.max,
            self.stl_to_step.max_at[0],
            self.stl_to_step.max_at[1],
            self.stl_to_step.max_at[2],
            self.stl_to_step.p99,
            self.stl_to_step.rms,
            self.stl_to_step.samples,
            self.threshold,
            100.0 * self.stl_buried_fraction,
            self.step_to_stl.max,
            self.step_to_stl.p99,
            self.step_only_regions,
            self.detail_threshold,
            self.step_only_area,
            b(&self.stl_bbox),
            b(&self.step_bbox),
            self.bbox_offsets[0],
            self.bbox_offsets[1],
            self.bbox_offsets[2],
            self.bbox_offsets[3],
            self.bbox_offsets[4],
            self.bbox_offsets[5],
        )
    }

    /// Fails unless the STEP matches the STL.
    pub fn check(&self, file: &Path) -> Result<()> {
        if self.ok() {
            return Ok(());
        }
        bail!(
            "[IY-F071] aero.cfd.surface = \"step\": {} does not describe the same rocket as rocket.stl (compared in the CFD frame, after the transform of the STL):\n  - {}\n  {}\n  likely cause: {}",
            file.display(),
            self.problems.join("\n  - "),
            self.summary(),
            self.hint.as_deref().unwrap_or("a different revision of the CAD model")
        )
    }
}

fn tri_area(t: &Triangle) -> f64 {
    0.5 * (t[1] - t[0]).cross(t[2] - t[0]).norm()
}

/// Compares the STEP tessellation `step` with the STL `stl` (both in the CFD frame).
pub fn register(stl: &[Triangle], step: &[Triangle], wall_size: f64, length: f64) -> Registration {
    let threshold = registration_threshold(wall_size, length);
    let detail = detail_threshold(wall_size, length);
    let mut r = Registration { threshold, detail_threshold: detail, ..Default::default() };
    r.stl_bbox = bbox(stl);
    r.step_bbox = bbox(step);
    for k in 0..6 {
        r.bbox_offsets[k] = r.step_bbox[k] - r.stl_bbox[k];
    }
    if stl.is_empty() || step.is_empty() {
        r.problems.push("an empty surface".into());
        return r;
    }
    // Bounding boxes first: a gross mismatch (unit, orientation) fails without the distance search, which would crawl
    // over a surface a thousand times too large.
    let m = BBOX_TOLERANCE * length;
    let axes = ["x", "y", "z"];
    if r.bbox_offsets[0].abs() > m {
        r.problems.push(format!("the nose tips differ: STEP x min {:.4} m, STL x min {:.4} m (tolerance {:.3e} m)", r.step_bbox[0], r.stl_bbox[0], m));
    }
    for (k, axis) in axes.iter().enumerate() {
        if r.step_bbox[k] > r.stl_bbox[k] + m || r.step_bbox[k + 3] < r.stl_bbox[k + 3] - m {
            r.problems.push(format!(
                "the STL extends beyond the STEP along {}: STL {:.4}..{:.4} m, STEP {:.4}..{:.4} m (tolerance {:.3e} m)",
                axis,
                r.stl_bbox[k],
                r.stl_bbox[k + 3],
                r.step_bbox[k],
                r.step_bbox[k + 3],
                m
            ));
        }
        let (es, et) = (r.stl_bbox[k + 3] - r.stl_bbox[k], r.step_bbox[k + 3] - r.step_bbox[k]);
        if et > (1.0 + BBOX_GROWTH) * es + m {
            r.problems.push(format!("the STEP is {:.3} times as large as the STL along {} ({:.4} m vs {:.4} m)", et / es.max(1e-300), axis, et, es));
        }
    }
    if !r.ok() {
        r.stl_to_step.max = f64::INFINITY;
        r.step_to_stl.max = f64::INFINITY;
        r.hint = Some(mismatch_hint(&r.stl_bbox, &r.step_bbox));
        return r;
    }
    // STL -> STEP, without the buried samples.
    let inside = InsideTest::new(step);
    let pts = fidelity::sample_points(stl, REGISTRATION_SAMPLES);
    let d = fidelity::point_distances(&pts, step);
    let total = d.len();
    let (kept, buried): (Vec<_>, Vec<_>) = d.into_iter().partition(|&(dist, p)| dist <= detail || !inside.inside(p));
    r.stl_buried_fraction = buried.len() as f64 / total.max(1) as f64;
    r.stl_to_step = fidelity::distance_stats(kept);
    // STEP -> STL at the triangle centroids; the STEP-only regions.
    let cen: Vec<Vec3> = step.iter().map(|t| (t[0] + t[1] + t[2]) / 3.0).collect();
    let back = fidelity::point_distances(&cen, stl);
    let only: Vec<usize> = (0..step.len()).filter(|&i| back[i].0 > detail).collect();
    r.step_only_area = only.iter().map(|&i| tri_area(&step[i])).sum::<f64>() + 0.0;
    r.step_only_regions = regions(step, &only, 1e-7 * length);
    r.step_to_stl = fidelity::distance_stats(back);
    if r.stl_to_step.max > threshold {
        r.problems.push(format!(
            "the STL lies up to {:.3e} m from the STEP surface (allowed {:.3e} m = max(2 wall_size, 1 % of the length)), at ({:.4}, {:.4}, {:.4})",
            r.stl_to_step.max, threshold, r.stl_to_step.max_at[0], r.stl_to_step.max_at[1], r.stl_to_step.max_at[2]
        ));
    }
    if r.stl_buried_fraction > 0.25 {
        r.problems.push(format!("{:.0} % of the STL lies inside the STEP solid (the STEP is larger than the STL)", 100.0 * r.stl_buried_fraction));
    }
    if !r.ok() {
        r.hint = Some(mismatch_hint(&r.stl_bbox, &r.step_bbox));
    }
    r
}

/// Likely cause of a mismatch from the bounding boxes: a unit (the length ratio is a unit ratio), a different
/// orientation (the extents match in another axis order, or the shape lies on the other side of the nose) or a
/// different revision.
fn mismatch_hint(stl: &[f64; 6], step: &[f64; 6]) -> String {
    let ext = |b: &[f64; 6]| [b[3] - b[0], b[4] - b[1], b[5] - b[2]];
    let (es, et) = (ext(stl), ext(step));
    let longest = |e: [f64; 3]| e.iter().copied().fold(0.0, f64::max);
    let ratio = longest(et) / longest(es).max(1e-300);
    for (r, what) in [
        (1000.0, "the STEP is in millimetres but read as metres"),
        (0.001, "the STEP is in metres but read as millimetres"),
        (25.4, "inch vs millimetre"),
        (1.0 / 25.4, "millimetre vs inch"),
        (0.0254, "inch vs metre"),
        (1.0 / 0.0254, "metre vs inch"),
        (10.0, "centimetre vs millimetre"),
        (0.1, "millimetre vs centimetre"),
        (100.0, "metre vs centimetre"),
        (0.01, "centimetre vs metre"),
        (304.8, "foot vs millimetre"),
    ] {
        if (ratio / r - 1.0).abs() < 0.05 {
            return format!(
                "units: the STEP is {ratio:.4} times the size of the STL ({what}); check step_unit (\"auto\" reads the unit the file declares) and rocket.stl_scale"
            );
        }
    }
    if (ratio - 1.0).abs() < 0.05 {
        return "a different orientation or position: the STEP must use the coordinate system of the STL (the same nose direction and origin; \
                rocket.nose_direction applies to both), or a different revision of the CAD model"
            .into();
    }
    format!("a different revision of the CAD model (the STEP is {ratio:.3} times the size of the STL)")
}

/// Number of connected regions of the triangles `sel` of `tris` (vertices welded within `tol`).
fn regions(tris: &[Triangle], sel: &[usize], tol: f64) -> usize {
    if sel.is_empty() {
        return 0;
    }
    let key = |v: Vec3| ((v.x / tol).round() as i64, (v.y / tol).round() as i64, (v.z / tol).round() as i64);
    let mut parent: Vec<usize> = (0..sel.len()).collect();
    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    let mut owner: HashMap<(i64, i64, i64), usize> = HashMap::new();
    for (k, &i) in sel.iter().enumerate() {
        for v in tris[i] {
            match owner.get(&key(v)) {
                Some(&o) => {
                    let (a, b) = (find(&mut parent, o), find(&mut parent, k));
                    if a != b {
                        parent[a.max(b)] = a.min(b);
                    }
                }
                None => {
                    owner.insert(key(v), k);
                }
            }
        }
    }
    (0..sel.len()).filter(|&k| find(&mut parent, k) == k).count()
}

// ---- prepare and mesh ---------------------------------------------------------------------------------------------

/// `fairing` in `params.json`: Euler tail fairing behind the base.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FairingParams {
    /// Cone length in base radii.
    pub tail_fairing: f64,
    /// Base radius of the body \[m\] (`Geometry::base_radius` of `rocket.stl`). The cone starts at the extent of the flat
    /// CAD base face when that is within 2 % of this radius; otherwise (fin trailing edges flush with the base belong to
    /// the face, whose extent reaches the fin tips) at 98 % of the circular body edge of the face (of this radius when
    /// the face has no such edge).
    pub base_radius: f64,
}

/// `fin_refine` in `params.json`: the fin faces (centre of mass outside the body profile by more than a tenth of the
/// span) are meshed at `fin_size`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FinRefine {
    pub fin_size: f64,
    pub span: f64,
    pub profile: Vec<[f64; 2]>,
}

/// The fin refinement of `opt` for `geom`: `None` without fins or when the fin size is the wall size (RANS default). The
/// size is that of the level of `size_factor`.
pub fn fin_refine(opt: &CfdOptions, geom: &Geometry) -> Option<FinRefine> {
    let (profile, fins) = mesh::cad_description(geom);
    let f = fins?;
    let fin_size = opt.level_fin_size(Some(f.thickness));
    (fin_size < opt.level_wall_size()).then_some(FinRefine { fin_size, span: f.span, profile })
}

/// Everything `mesh_step.py` reads (`params.json`); the prepare mode uses the first group only.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StepParams {
    /// `prepare` or `mesh`.
    pub mode: String,
    pub step_file: String,
    pub unit_scale: f64,
    pub affine: [f64; 12],
    /// Base plane `x = length` of the geometry extracted from the STL.
    pub length: f64,
    pub base_tol: f64,
    pub heal_tol: f64,
    pub tess_size: f64,
    pub sym_tol: f64,
    pub sym_points: usize,
    pub fairing: Option<FairingParams>,
    pub prepared_brep: String,
    pub tess_stl: String,
    pub report_json: String,
    // mesh
    pub farfield_radius: f64,
    pub center_x: f64,
    pub wall_size: f64,
    pub max_size: f64,
    pub growth: f64,
    pub min_size: f64,
    pub curvature_elements: usize,
    /// `full`, `half` (y >= 0) or `quarter` (y >= 0, z >= 0, mirrored about z = 0).
    pub meshed: String,
    /// The half / quarter is mirrored about y = 0 to the full domain (no `symmetry` marker).
    pub y_mirror: bool,
    /// gmsh 3D algorithm: 10 = HXT, 1 = Delaunay (retry).
    pub algorithm3d: u32,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bl: Option<BlParams>,
    /// Fin refinement ([`CfdOptions::fin_size_for`] below `wall_size`): the size on the fin faces, the fin span and the
    /// extracted body profile `(x, r)` that tell the fin faces from the body; `None` = no fin refinement.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fin_refine: Option<FinRefine>,
    /// Fin-tip edge refinement of the RANS mesh ([`crate::tip_edges`]): the tip faces and the edge size of their boundary
    /// curves; `None` = the mesh of the wall size alone (and `mesh_step.py` as it is).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tip_refine: Option<crate::tip_edges::TipRefine>,
    /// Near-wake box of the RANS mesh ([`crate::wake_box`]); `None` = the mesh without it (and `bl_layer.py` as it is).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wake: Option<crate::wake_box::WakeBox>,
    pub out_su2: String,
    pub stats_json: String,
    pub threads: usize,
}

/// The parameters of the prepare mode that change its result.
#[derive(Serialize)]
struct PrepareKey<'a> {
    unit_scale: f64,
    affine: &'a [f64; 12],
    length: f64,
    base_tol: f64,
    heal_tol: f64,
    tess_size: f64,
    sym_tol: f64,
    sym_points: usize,
    fairing: &'a Option<FairingParams>,
}

/// Entries of the CFD-frame transform ([`cfd_affine`]) smaller in magnitude than this are rounding residues of a zero entry
/// (about 1e-18 where the rotation maps an axis onto an axis, and not the same on every machine); the keys take them as zero.
const AFFINE_ZERO: f64 = 1e-12;

/// `p` as the keys read it: the entries of the transform below [`AFFINE_ZERO`] (a negative zero among them) set to zero.
fn keyed(p: &StepParams) -> StepParams {
    StepParams { affine: p.affine.map(|v| if v.abs() < AFFINE_ZERO { 0.0 } else { v }), ..p.clone() }
}

/// The parameters stored in the file `path` (`prepare_params.json`, `params.json`), when they can be read.
fn stored_params(path: &Path) -> Option<StepParams> {
    std::fs::read_to_string(path).ok().and_then(|t| serde_json::from_str(&t).ok())
}

/// The keys that a stamp of the key `hash` of the parameters `p` may hold from before: the earlier keys (`earlier`) of `p` (a
/// stamp written on this machine), and those of the parameters `stored` with the stamp when their key (`key`) is `hash` (a stamp
/// written on a machine whose floating-point sums differ in the last digit).
fn earlier_keys(
    p: &StepParams,
    stored: Option<StepParams>,
    hash: &str,
    key: impl Fn(&StepParams) -> String,
    earlier: impl Fn(&StepParams) -> [String; 2],
) -> Vec<String> {
    let mut keys = earlier(p).to_vec();
    if let Some(s) = stored.filter(|s| key(s) == hash) {
        keys.extend(earlier(&s));
    }
    keys
}

/// The parameters `s` stored with a mesh, read as the request `p` the mesh is stamped for: `params.json` holds the parameters
/// of the run that made the mesh, whose 3D algorithm (the Delaunay retry) and fin-tip edge size (an accepted attempt of the
/// refinement) are not those of the request, so they are taken from `p`. A stamp of another request is not taken by this: its
/// hash is none of the earlier hashes of these parameters ([`earlier_keys`]).
fn as_requested(mut s: StepParams, p: &StepParams) -> StepParams {
    s.algorithm3d = p.algorithm3d;
    if let (Some(t), Some(r)) = (s.tip_refine.as_mut(), p.tip_refine.as_ref()) {
        t.size = r.size;
    }
    s
}

/// Cache key of the prepare mode: the file bytes, the prepare parameters and the script. The numbers enter rounded to
/// [`crate::case::HASH_DIGITS`] significant digits ([`crate::case::hash_json`]) and the zero entries of the transform as zero
/// ([`AFFINE_ZERO`]), so that a machine whose floating-point sums differ in the last digit has the same key.
pub fn prepare_hash(p: &StepParams, file_bytes: &[u8]) -> String {
    prepare_hash_of(&keyed(p), file_bytes, |k| crate::case::hash_json(k))
}

/// The earlier forms of [`prepare_hash`]: the numbers rounded with the transform as computed, and the numbers as they are.
fn earlier_prepare_hashes(p: &StepParams, file_bytes: &[u8]) -> [String; 2] {
    [prepare_hash_of(p, file_bytes, |k| crate::case::hash_json(k)), prepare_hash_of(p, file_bytes, |k| serde_json::to_string(k).unwrap_or_default())]
}

/// The keys that the prepare stamps in `dir` may hold from before for the parameters `p` ([`earlier_keys`]; the parameters stored
/// with them are `prepare_params.json`).
fn earlier_prepare_keys(p: &StepParams, file_bytes: &[u8], dir: &Path) -> Vec<String> {
    let stored = stored_params(&dir.join("prepare_params.json"));
    earlier_keys(p, stored, &prepare_hash(p, file_bytes), |q| prepare_hash(q, file_bytes), |q| earlier_prepare_hashes(q, file_bytes))
}

fn prepare_hash_of(p: &StepParams, file_bytes: &[u8], json_of: impl Fn(&PrepareKey<'_>) -> String) -> String {
    let k = PrepareKey {
        unit_scale: p.unit_scale,
        affine: &p.affine,
        length: p.length,
        base_tol: p.base_tol,
        heal_tol: p.heal_tol,
        tess_size: p.tess_size,
        sym_tol: p.sym_tol,
        sym_points: p.sym_points,
        fairing: &p.fairing,
    };
    hash_parts(&[file_bytes, json_of(&k).as_bytes(), SCRIPT.as_bytes()])
}

/// Mesh hash: the file bytes, every parameter (paths, mode and thread count excluded) and the scripts. With the fin-tip edge
/// refinement (`tip_refine`) the script is the extended `mesh_step.py`, and `tip_edges.py` and the quality rule with the
/// attempts ([`tip_edges::rule_key`]) enter as well; without it the hash is that of the unrefined mesh. With the near-wake
/// box (`wake`) `bl_layer.py` is the extended one and `wake_box.py` enters last; without it the hash is that of the mesh
/// without the box. The numbers enter rounded and the zero entries of the transform as zero, as in [`prepare_hash`].
pub fn step_mesh_hash(p: &StepParams, file_bytes: &[u8]) -> String {
    step_mesh_hash_of(&keyed(p), file_bytes, crate::case::hash_json)
}

/// The earlier forms of [`step_mesh_hash`]: the numbers rounded with the transform as computed, and the numbers as they are.
fn earlier_step_mesh_hashes(p: &StepParams, file_bytes: &[u8]) -> [String; 2] {
    [step_mesh_hash_of(p, file_bytes, crate::case::hash_json), step_mesh_hash_of(p, file_bytes, |q| serde_json::to_string(q).unwrap_or_default())]
}

/// The hashes that the mesh stamp in `dir` may hold from before for the parameters `p` ([`earlier_keys`]; the parameters stored
/// with it are `params.json`, read as those of the request [`as_requested`]).
fn earlier_mesh_keys(p: &StepParams, file_bytes: &[u8], dir: &Path) -> Vec<String> {
    let stored = stored_params(&dir.join("params.json")).map(|s| as_requested(s, p));
    earlier_keys(p, stored, &step_mesh_hash(p, file_bytes), |q| step_mesh_hash(q, file_bytes), |q| earlier_step_mesh_hashes(q, file_bytes))
}

fn step_mesh_hash_of(p: &StepParams, file_bytes: &[u8], json_of: impl Fn(&StepParams) -> String) -> String {
    let mut q = p.clone();
    for s in [&mut q.mode, &mut q.step_file, &mut q.prepared_brep, &mut q.tess_stl, &mut q.report_json, &mut q.out_su2, &mut q.stats_json] {
        s.clear();
    }
    q.threads = 0;
    let json = json_of(&q);
    let bl_layer = wake_box::bl_layer_script(q.wake.as_ref());
    let (script, rule) = if q.tip_refine.is_some() { (tip_edges::mesh_script(SCRIPT), tip_edges::rule_key()) } else { (String::new(), String::new()) };
    let mut parts: Vec<&[u8]> = Vec::with_capacity(8);
    if q.tip_refine.is_some() {
        parts.extend([
            file_bytes,
            json.as_bytes(),
            script.as_bytes(),
            bl_layer.as_bytes(),
            mesh::WRITER.as_bytes(),
            tip_edges::SCRIPT.as_bytes(),
            rule.as_bytes(),
        ]);
    } else {
        parts.extend([file_bytes, json.as_bytes(), SCRIPT.as_bytes(), bl_layer.as_bytes(), mesh::WRITER.as_bytes()]);
    }
    if q.wake.is_some() {
        parts.push(wake_box::SCRIPT.as_bytes());
    }
    hash_parts(&parts)
}

/// One face of the B-rep (`step_report.json`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FaceInfo {
    pub tag: i64,
    #[serde(rename = "type")]
    pub kind: String,
    pub area: f64,
    pub centroid: [f64; 3],
    pub normal: [f64; 3],
    pub planar: bool,
    /// `2 area / perimeter` \[m\] (the width of a strip, the radius of a disc).
    pub width: f64,
    pub bbox: [f64; 6],
    pub base: bool,
}

/// `step_report.json` of the prepare mode.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StepReport {
    pub solids_in_file: usize,
    pub faces_in_file: usize,
    pub notes: Vec<String>,
    pub solids: usize,
    pub volume: f64,
    pub area: f64,
    pub bbox: [f64; 6],
    pub faces: Vec<FaceInfo>,
    pub face_triangles: Vec<usize>,
    pub smallest_face_width: f64,
    pub smallest_face: Option<i64>,
    pub smallest_edge: f64,
    pub symmetry_y: PlaneCheck,
    pub symmetry_z: PlaneCheck,
    pub fairing: Option<serde_json::Value>,
    #[serde(default)]
    pub seconds: f64,
}

/// What the STEP pipeline derived (stored in `cfd_report.json` and shown by `cfd-check --mesh`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StepMeshInfo {
    pub file: String,
    /// `step`, `iges` or `brep`.
    pub format: String,
    /// Metres per unit declared by the file (`None`: none declared).
    pub file_unit_m: Option<f64>,
    /// `step_unit` as configured and the scale it implies.
    pub step_unit: String,
    pub unit_scale: f64,
    pub solids_in_file: usize,
    pub solids: usize,
    pub faces: usize,
    pub base_faces: usize,
    pub volume: f64,
    pub area: f64,
    /// Import notes (sewing, healing, fusion).
    pub import_notes: Vec<String>,
    pub registration: Registration,
    pub symmetry: SymmetryDecision,
    /// `full`, `half` (SU2 half domain), `half_mirrored`, `quarter_half` (quarter mirrored about z = 0) or
    /// `quarter_full`.
    pub domain: String,
    /// `fairing`, `flat` or `none` (RANS).
    pub base_treatment: String,
    pub fairing: Option<serde_json::Value>,
    /// Smallest face width \[m\] and the smallest mesh size it gives ([`min_size`]).
    pub smallest_feature: f64,
    pub min_size: f64,
    pub warnings: Vec<String>,
}

impl StepMeshInfo {
    /// Text for `cfd-check --mesh`.
    pub fn summary(&self) -> String {
        let unit = match self.file_unit_m {
            Some(u) => format!("declared {u} m"),
            None => "none declared".into(),
        };
        let mut s = format!(
            "  file        {} ({}, unit {unit}, step_unit {}, scale {})\n  shape       {} solid(s) in the file, {} after fusion; {} faces ({} base), area {:.5} m^2, volume {:.6} m^3\n  details     {} STEP-only region(s), {:.3e} m^2; smallest face width {:.3e} m -> smallest mesh size {:.3e} m\n  domain      {}: {}\n  base        {}{}\n  {}",
            self.file,
            self.format,
            self.step_unit,
            self.unit_scale,
            self.solids_in_file,
            self.solids,
            self.faces,
            self.base_faces,
            self.area,
            self.volume,
            self.registration.step_only_regions,
            self.registration.step_only_area,
            self.smallest_feature,
            self.min_size,
            self.domain,
            self.symmetry.summary(),
            self.base_treatment,
            self.fairing.as_ref().map_or(String::new(), |f| format!(" {f}")),
            self.registration.summary()
        );
        for n in &self.import_notes {
            s += &format!("\n  note: {n}");
        }
        for w in &self.warnings {
            s += &format!("\n  warning: {w}");
        }
        s
    }
}

/// Whether the stamp file `stamp` holds the key `hash`, or one of the keys `earlier` of the same parameters written before
/// ([`earlier_prepare_keys`]), which is written again with `hash`.
fn under_key(stamp: &Path, hash: &str, earlier: &[String]) -> bool {
    let stamped = std::fs::read_to_string(stamp).map(|t| t.trim().to_string()).unwrap_or_default();
    if stamped != hash && earlier.contains(&stamped) {
        let _ = std::fs::write(stamp, hash);
        return true;
    }
    stamped == hash
}

/// A mesh of [`run_mesh`] or [`run_tip_mesh`]: its statistics, the hash of the mesh in the directory, whether it was there
/// before, and the hash it was stamped with before ([`mesh::Stamp::previous`]).
type Meshed = (MeshStats, String, bool, Option<String>);

/// The statistics and the earlier hash of the mesh stamped in `stamp_path`, whose file `su2` is there, when `fits` takes its
/// statistics and the stamp is of the hash `hash`, or of one of the hashes `earlier` of the same parameters
/// ([`earlier_mesh_keys`]: it is stamped again with `hash`, the earlier hash kept).
fn stored_mesh(stamp_path: &Path, su2: &Path, hash: &str, earlier: &[String], fits: impl Fn(&MeshStats) -> bool) -> Option<(MeshStats, Option<String>)> {
    let st = std::fs::read_to_string(stamp_path).ok().and_then(|t| serde_json::from_str::<mesh::Stamp>(&t).ok())?;
    if !su2.exists() || !fits(&st.stats) {
        return None;
    }
    if st.hash == hash {
        return Some((st.stats, st.previous));
    }
    if !earlier.contains(&st.hash) {
        return None;
    }
    let _ = mesh::write_stamp(stamp_path, hash, &st.stats, Some(&st.hash));
    Some((st.stats, Some(st.hash)))
}

/// The base treatment in effect and the warnings it implies.
pub fn base_treatment_notes(opt: &CfdOptions) -> (&'static str, Vec<String>) {
    if opt.model != FlowModel::Euler {
        return ("none", Vec::new());
    }
    match opt.base_treatment {
        Some(BaseTreatment::Fairing) => (
            "fairing",
            vec![format!(
                "[IY-F511] base_treatment = fairing: the CAD shape is MODIFIED, an exact cone of {} base radii (cut at 10 % of the base radius) is fused with the solid behind its flat base; \
                 the base is not integrated, the base drag comes from the empirical base term",
                opt.tail_fairing
            )],
        ),
        _ => (
            "flat",
            vec!["[IY-F510] base_treatment = flat: the flat base is kept; the inviscid flow behind it is ill-posed, so the Euler solution is likely not to converge (cases that do not converge fail); the base is not integrated, the base drag comes from the empirical base term".to_string()],
        ),
    }
}

/// The parameters of both modes for `opt` (the mesh fields of the domain are filled by [`ensure_mesh_step`]).
fn base_params(opt: &CfdOptions, geom: &Geometry, dir: &Path, threads: usize, unit_scale: f64, treatment: &str) -> StepParams {
    let l = geom.length;
    let r = opt.farfield * l;
    let p = |n: &str| dir.join(n).display().to_string();
    let sizes = mesh::LevelSizes::new(opt, None, r, CURVATURE_ELEMENTS);
    StepParams {
        mode: "prepare".into(),
        step_file: std::path::absolute(&opt.step_file).unwrap_or_else(|_| opt.step_file.clone()).display().to_string(),
        unit_scale,
        affine: cfd_affine(geom),
        length: l,
        base_tol: 1e-4 * l,
        heal_tol: 1e-6 * l,
        tess_size: (2.0 * sizes.wall_size).clamp(l / 1000.0, l / 300.0),
        sym_tol: symmetry::SYMMETRY_TOL * l,
        sym_points: SYMMETRY_POINTS,
        fairing: (treatment == "fairing").then_some(FairingParams { tail_fairing: opt.tail_fairing, base_radius: geom.base_radius }),
        prepared_brep: p("step_prepared.brep"),
        tess_stl: p("step_surface.stl"),
        report_json: p("step_report.json"),
        farfield_radius: r,
        center_x: 0.5 * l,
        wall_size: sizes.wall_size,
        max_size: sizes.max_size,
        growth: sizes.growth,
        min_size: sizes.wall_size / MIN_SIZE_DIVISOR,
        curvature_elements: sizes.curvature_elements,
        meshed: "full".into(),
        y_mirror: false,
        algorithm3d: 10,
        bl: None,
        fin_refine: fin_refine(opt, geom),
        tip_refine: None,
        wake: None,
        out_su2: p("mesh.su2"),
        stats_json: p("mesh_stats.json"),
        threads: threads.max(1),
    }
}

/// Reads the CAD file and works out its format, declared unit and unit scale.
fn read_file(opt: &CfdOptions) -> Result<(Vec<u8>, &'static str, Option<f64>, f64)> {
    let path = &opt.step_file;
    let format = cad_format(path).with_context(|| format!("[IY-F072] aero.cfd.step_file {}: not a STEP, IGES or BREP file", path.display()))?;
    let bytes = std::fs::read(path).with_context(|| format!("[IY-F073] cannot read the CAD file aero.cfd.step_file = {}", path.display()))?;
    let declared = file_unit_metres(format, &bytes);
    let scale = unit_scale(opt.step_unit, format, declared, path)?;
    Ok((bytes, format, declared, scale))
}

fn python(opt: &CfdOptions) -> Result<(std::path::PathBuf, Option<std::path::PathBuf>)> {
    let tools = tools::check_tools(opt, &[]);
    if !tools.gmsh.ok() {
        bail!("{}", crate::not_installed_message(&tools, opt));
    }
    Ok((tools.gmsh.path.clone().context("no python with gmsh")?, tools.prefix.clone()))
}

/// Runs the prepare mode unless its outputs for this hash exist; returns the report and the tessellation.
fn ensure_prepared(opt: &CfdOptions, dir: &Path, params: &StepParams, bytes: &[u8]) -> Result<(StepReport, Vec<Triangle>)> {
    let hash = prepare_hash(params, bytes);
    let stamp = dir.join("step_prepare.json");
    let have = [&params.prepared_brep, &params.tess_stl, &params.report_json].iter().all(|f| Path::new(f.as_str()).exists());
    if !(have && under_key(&stamp, &hash, &earlier_prepare_keys(params, bytes, dir))) {
        let _ = std::fs::remove_file(&stamp);
        let (py, prefix) = python(opt)?;
        std::fs::write(dir.join("mesh_step.py"), SCRIPT)?;
        std::fs::write(dir.join("su2_writer.py"), mesh::WRITER)?;
        std::fs::write(dir.join("bl_layer.py"), mesh::BL_LAYER)?;
        std::fs::write(dir.join("prepare_params.json"), serde_json::to_string_pretty(&StepParams { mode: "prepare".into(), ..params.clone() })?)?;
        run_python(&py, prefix.as_deref(), dir, "mesh_step.py", "prepare_params.json", "prepare.log", "PREPARE_OK", "the import of the CAD file")?;
        std::fs::write(&stamp, &hash)?;
    }
    let report: StepReport = serde_json::from_str(&std::fs::read_to_string(&params.report_json)?).with_context(|| format!("bad {}", params.report_json))?;
    let tess = geom::stl::read_stl(Path::new(&params.tess_stl))?;
    Ok((report, tess))
}

/// Imports, registers and checks the symmetry of the CAD file without meshing (cached below `<workdir>/mesh/`).
/// `raw` is the STL in metres. Returns the registration (not checked) and the symmetry decision.
pub fn check_step(opt: &CfdOptions, geom: &Geometry, raw: &[Triangle], workdir: &Path) -> Result<(Registration, SymmetryDecision)> {
    opt.validate()?;
    let dir = workdir.join("mesh");
    std::fs::create_dir_all(&dir).with_context(|| format!("cannot create {}", dir.display()))?;
    let (bytes, _, _, scale) = read_file(opt)?;
    let params = base_params(opt, geom, &dir, 1, scale, base_treatment_notes(opt).0);
    let (report, tess) = ensure_prepared(opt, &dir, &params, &bytes)?;
    let reg = register(&crate::surface::to_cfd_frame(raw, geom), &tess, opt.wall_size, geom.length);
    let decision = decide(opt, &report)?;
    Ok((reg, decision))
}

/// The options the symmetry decision is made with: no quarter mesh for RANS.
fn symmetry_options(opt: &CfdOptions) -> CfdOptions {
    CfdOptions { z_mirror_mesh: opt.z_mirror_mesh && opt.model == FlowModel::Euler, ..opt.clone() }
}

fn decide(opt: &CfdOptions, report: &StepReport) -> Result<SymmetryDecision> {
    symmetry::decide(&symmetry_options(opt), &report.symmetry_y, &report.symmetry_z)
        .map_err(|e| anyhow::anyhow!("{}", e.to_string().replace("the united STL is not", "the CAD shape is not")))
}

/// The prism layer of the RANS mesh of the Mach number `mach` as the CAD mesh uses it: [`mesh::bl_params`] with the CAD edges
/// left as they are (no blunting). A function of the geometry, the options and `mach` only.
pub fn step_bl(ropt: &CfdOptions, geom: &Geometry, atm: &Atmosphere, mach: f64) -> BlParams {
    let mut bl = mesh::bl_params(ropt, geom, atm, mach);
    let mut b = Some(&mut bl);
    while let Some(x) = b {
        x.edge_blunt = 0.0;
        b = x.retry.as_deref_mut();
    }
    bl
}

/// The parameters of the mesh mode for the Mach number `mach`: `params` (the options, the shape and the domain) with the
/// output below `mdir` and, for RANS, the prism layer of `mach` ([`step_bl`]) and, when `wake` (the options ask for the
/// near-wake box and the shape has a base plane for it), the box of that layer ([`wake_box::request`]). The hash of the result
/// ([`step_mesh_hash`]) is a function of the options, the shape and `mach` only: the other Mach numbers of the run do not
/// enter.
fn mach_params(params: &StepParams, mdir: &Path, ropt: &CfdOptions, geom: &Geometry, atm: &Atmosphere, mach: f64, wake: bool) -> StepParams {
    let bl = (ropt.model == FlowModel::Rans).then(|| step_bl(ropt, geom, atm, mach));
    let wake = bl.as_ref().filter(|_| wake).map(|b| wake_box::request(geom, b, params.wall_size, params.growth));
    StepParams {
        out_su2: mdir.join("mesh.su2").display().to_string(),
        stats_json: mdir.join("mesh_stats.json").display().to_string(),
        bl,
        wake,
        ..params.clone()
    }
}

/// Meshes the CAD file (see the module documentation), one mesh per entry of `machs`: RANS builds the prism layer for each
/// Mach number into `<workdir>/mesh-M<mach>/` ([`mesh::mesh_dir`]), the import (prepare stage) being shared in
/// `<workdir>/mesh/`; Euler has one mesh for all Mach numbers (pass its single entry, see [`mesh::mesh_machs`]). `raw` is
/// the STL in metres (the registration reference) and `atm` the freestream of the cases (RANS prism layer). Returns the
/// meshes in the order of `machs` and the options with the symmetry of the shape resolved: the case matrix and the SU2
/// configuration must be made from them.
pub fn ensure_mesh_step(
    opt: &CfdOptions,
    geom: &Geometry,
    raw: &[Triangle],
    atm: &Atmosphere,
    machs: &[f64],
    workdir: &Path,
    threads: usize,
) -> Result<(Vec<MeshResult>, CfdOptions)> {
    opt.validate()?;
    if machs.is_empty() {
        bail!("[IY-C100] aero.cfd.machs must be a non-empty list of positive Mach numbers");
    }
    // The import (prepare stage) is shared; the meshes of the Mach numbers are in their own directories (`mesh::mesh_dir`).
    let dir = workdir.join("mesh");
    std::fs::create_dir_all(&dir).with_context(|| format!("cannot create {}", dir.display()))?;
    let (treatment, mut warnings) = base_treatment_notes(opt);
    for w in &warnings {
        eprintln!("{}", crate::coded_line("warning", "aero.cfd:", w));
    }
    let (bytes, format, declared, scale) = read_file(opt)?;
    let mut params = base_params(opt, geom, &dir, threads, scale, treatment);
    let (report, tess) = ensure_prepared(opt, &dir, &params, &bytes)?;
    // Registration against the STL the flight model was extracted from.
    let reg = register(&crate::surface::to_cfd_frame(raw, geom), &tess, opt.wall_size, geom.length);
    reg.check(&opt.step_file)?;
    if let Some(e) = report.fairing.as_ref().and_then(|f| f.get("error")).and_then(|e| e.as_str()) {
        bail!("[IY-F074] aero.cfd.surface = \"step\": {e}");
    }
    let base_faces = report.faces.iter().filter(|f| is_base_face(f.centroid[0], f.planar, f.normal[0], geom.length, params.base_tol)).count();
    if base_faces == 0 && treatment != "fairing" {
        bail!(
            "[IY-F075] aero.cfd.surface = \"step\": the shape has no base faces (aft-facing faces at the base x = {:.4} m of the STL geometry); the CAD model must end in a flat base",
            geom.length
        );
    }
    let mut decision = decide(opt, &report)?;
    eprintln!("note: aero.cfd: {}", decision.summary());
    // The quarter (y >= 0, z >= 0) needs a boolean with the edge y = z = 0 through the nose tip, which OpenCASCADE cannot
    // always do on an imported shape; then the half is meshed (the shape is still verified symmetric about z = 0, but the
    // half mesh is not exactly z-symmetric, so -alpha is solved). The failure is remembered per prepared shape.
    let quarter_stamp = dir.join("step_quarter_failed.json");
    let prep_hash = prepare_hash(&params, &bytes);
    let earlier_prep = earlier_prepare_keys(&params, &bytes, &dir);
    if decision.meshed == "quarter" && under_key(&quarter_stamp, &prep_hash, &earlier_prep) {
        half_instead_of_quarter(&mut decision);
    }
    // The same for the half (y >= 0): when its boolean fails on the imported shape, the full domain is meshed (the mesh needs no
    // cut). The case matrix is that of the shape symmetry in effect; only the SU2 domain and the cost change.
    let half_stamp = dir.join("step_half_failed.json");
    if decision.meshed == "half" && under_key(&half_stamp, &prep_hash, &earlier_prep) {
        full_instead_of_half(&mut decision);
    }
    if report.solids > 1 {
        warnings.push(format!("[IY-F512] the CAD file holds {} disjoint solids; all of them are walls of the CFD mesh", report.solids));
    }
    let feature = report.smallest_face_width;
    params.mode = "mesh".into();
    params.min_size = opt.level_length(min_size(feature, opt.wall_size));
    // The fin tip faces of the shape for the edge refinement of the RANS meshes (the same for every Mach number).
    let tips = tip_selection(opt, &report.faces, geom);
    if let Some(tip_edges::Selection::NoTipFace(why)) = &tips {
        eprintln!("note: aero.cfd: the fin-tip edge refinement is not applied: {why}");
    }
    // The near-wake box: asked for, and a base plane of the shape to start it at (the same for every Mach number).
    let coverage = wake_box::base_coverage(&report.faces, geom.length, geom.base_radius, params.base_tol);
    let wake_applies = opt.refines_wake() && wake_box::applicability(geom, Some(coverage)) == wake_box::Applicability::Applicable;
    if let Some(w) = mesh::wake_record(opt, geom, Some(coverage), None).filter(|_| !wake_applies) {
        eprintln!("note: aero.cfd: the near-wake refinement is not applied: {}", w.reason.as_deref().unwrap_or(""));
    }
    'meshes: loop {
        // `apply` takes the quarter mesh (z_mirror_mesh) from the decision.
        let ropt = symmetry::apply(&symmetry_options(opt), &decision);
        let domain = match (decision.meshed.as_str(), ropt.symmetry) {
            ("quarter", true) => "quarter_half",
            ("quarter", false) => "quarter_full",
            ("half", true) => "half",
            ("half", false) => "half_mirrored",
            _ => "full",
        };
        params.meshed = decision.meshed.clone();
        params.y_mirror = decision.meshed != "full" && !ropt.symmetry;
        // One mesh per Mach number for RANS (the prism layer follows its freestream); the import above is shared.
        let mut built = Vec::new();
        for (i, &mach) in machs.iter().enumerate() {
            let mdir = mesh::mesh_dir(opt, workdir, mach);
            std::fs::create_dir_all(&mdir).with_context(|| format!("cannot create {}", mdir.display()))?;
            let p = mach_params(&params, &mdir, &ropt, geom, atm, mach, wake_applies);
            let result = match &tips {
                Some(tip_edges::Selection::Faces(f)) => run_tip_mesh(opt, &mdir, &p, &tip_edges::request(f.clone(), opt.level_wall_size()), &bytes),
                _ => run_mesh(opt, &mdir, &p, &bytes),
            };
            match result {
                Ok((mut stats, hash, was_cached, previous)) => {
                    match &tips {
                        Some(tip_edges::Selection::NoFins) => stats.tip_refinement = Some(tip_edges::TipRecord::not_applicable("the rocket has no fins")),
                        Some(tip_edges::Selection::NoTipFace(why)) => {
                            stats.tip_refinement = Some(tip_edges::TipRecord::not_applicable(format!("no fin tip face: {why}")))
                        }
                        _ => {}
                    }
                    match stats.tip_refinement.as_ref() {
                        Some(t) if t.status == tip_edges::TipStatus::Fallback => {
                            let w = tip_edges::fallback_warning(mach, t);
                            eprintln!("{}", crate::coded_line("warning", "aero.cfd:", &w));
                            warnings.push(w);
                        }
                        Some(t) if t.applied() => eprintln!("note: aero.cfd: RANS mesh of M = {mach}: {}", t.summary()),
                        _ => {}
                    }
                    stats.wake_refinement = mesh::wake_record(opt, geom, Some(coverage), p.wake.as_ref());
                    if let Some(w) = stats.wake_refinement.as_ref() {
                        wake_box::record_in_stats_file(Path::new(&p.stats_json), w);
                        if w.is_applied() {
                            eprintln!("note: aero.cfd: RANS mesh of M = {mach}: {}", w.summary());
                        }
                    }
                    if opt.model == FlowModel::Rans && machs.len() > 1 {
                        eprintln!("{}", mesh::mach_mesh_note(mach, i, machs.len(), &stats, was_cached));
                    }
                    built.push((mach, mdir, stats, hash, was_cached, previous))
                }
                Err(e) if decision.meshed == "quarter" && e.to_string().contains(QUARTER_FAILED) => {
                    eprintln!("note: aero.cfd: the quarter domain cannot be cut from the CAD shape; meshing the half domain");
                    std::fs::write(&quarter_stamp, &prep_hash)?;
                    half_instead_of_quarter(&mut decision);
                    continue 'meshes;
                }
                Err(e) if decision.meshed == "half" && e.to_string().contains(HALF_FAILED) => {
                    eprintln!("note: aero.cfd: the half domain cannot be cut from the CAD shape; meshing the full domain");
                    std::fs::write(&half_stamp, &prep_hash)?;
                    full_instead_of_half(&mut decision);
                    continue 'meshes;
                }
                Err(e) if opt.model == FlowModel::Rans => return Err(mesh::mesh_error_at(e, mach)),
                Err(e) => return Err(e),
            }
        }
        let info = StepMeshInfo {
            file: opt.step_file.display().to_string(),
            format: format.into(),
            file_unit_m: declared,
            step_unit: format!("{:?}", opt.step_unit).to_lowercase(),
            unit_scale: scale,
            solids_in_file: report.solids_in_file,
            solids: report.solids,
            faces: report.faces.len(),
            base_faces,
            volume: report.volume,
            area: report.area,
            import_notes: report.notes.clone(),
            registration: reg,
            symmetry: decision,
            domain: domain.into(),
            base_treatment: treatment.into(),
            fairing: report.fairing.clone(),
            smallest_feature: feature,
            min_size: params.min_size,
            warnings,
        };
        let rans = opt.model == FlowModel::Rans;
        let meshes = built
            .into_iter()
            .map(|(mach, mdir, stats, hash, was_cached, previous)| MeshResult {
                mach: rans.then_some(mach),
                su2: mdir.join("mesh.su2"),
                hash,
                stats,
                cached: was_cached,
                stl: None,
                step: Some(info.clone()),
                previous,
            })
            .collect();
        return Ok((meshes, ropt));
    }
}

/// The fin-tip edge refinement the RANS meshes of `opt` ask for on the faces `faces` of the prepared shape: `None` for Euler
/// and for `tip_refinement = false` (the meshes are those without the key), otherwise what [`tip_edges::select`] finds.
pub fn tip_selection(opt: &CfdOptions, faces: &[FaceInfo], geom: &Geometry) -> Option<tip_edges::Selection> {
    (opt.model == FlowModel::Rans && opt.tip_refinement_enabled()).then(|| tip_edges::select(faces, geom.fins.as_ref(), opt.wall_size))
}

/// Marker of `mesh_step.py` when the quarter domain cannot be cut from the shape.
const QUARTER_FAILED: &str = "QUARTER_FAILED";

/// Marker of `mesh_step.py` when the half domain cannot be cut from the shape.
const HALF_FAILED: &str = "HALF_FAILED";

/// The decision when the half domain cannot be cut: the shape symmetry in effect stays (it was verified on the surface), the mesh
/// is the full domain, so the SU2 domain is the full one ([`symmetry::apply`]) and both signs of the angles are solved as for
/// any symmetry without the quarter mesh.
fn full_instead_of_half(d: &mut SymmetryDecision) {
    d.meshed = "full".into();
    d.reason += "; the half domain cannot be cut from the CAD shape (OpenCASCADE boolean), so the full domain is meshed";
}

fn half_instead_of_quarter(d: &mut SymmetryDecision) {
    d.meshed = "half".into();
    d.reason += "; the quarter domain cannot be cut from the CAD shape (OpenCASCADE boolean), so the half is meshed and -alpha is solved";
}

/// Runs the mesh mode unless the mesh of this hash exists (HXT, then a Delaunay retry for Euler). Returns the statistics,
/// the mesh hash and whether the mesh was cached.
fn run_mesh(opt: &CfdOptions, dir: &Path, params: &StepParams, bytes: &[u8]) -> Result<Meshed> {
    let hash = step_mesh_hash(params, bytes);
    let su2 = dir.join("mesh.su2");
    let stamp_path = dir.join("mesh.json");
    if let Some((mut stats, previous)) = stored_mesh(&stamp_path, &su2, &hash, &earlier_mesh_keys(params, bytes, dir), |_| true) {
        if mesh::record_level(&mut stats, &su2, Path::new(&params.stats_json), opt.size_factor, params.length) {
            mesh::write_stamp(&stamp_path, &hash, &stats, previous.as_deref())?;
        }
        return Ok((stats, hash, true, previous));
    }
    let _ = std::fs::remove_file(&stamp_path);
    let (py, prefix) = python(opt)?;
    std::fs::write(dir.join("mesh_step.py"), SCRIPT)?;
    std::fs::write(dir.join("su2_writer.py"), mesh::WRITER)?;
    wake_box::write_scripts(dir, params.wake.as_ref())?;
    let _ = std::fs::remove_file(dir.join("params_retry.json"));
    std::fs::write(dir.join("params.json"), serde_json::to_string_pretty(params)?)?;
    let what = "gmsh meshing of the CAD surface";
    if let Err(e) = run_python(&py, prefix.as_deref(), dir, "mesh_step.py", "params.json", "mesh.log", "MESH_OK", what) {
        if params.bl.is_some() || e.to_string().contains(QUARTER_FAILED) || e.to_string().contains(HALF_FAILED) {
            return Err(e);
        }
        // HXT can fail on a surface mesh it cannot recover; Delaunay (a fresh process) is slower but more tolerant.
        eprintln!("note: aero.cfd: HXT could not mesh the volume, retrying with Delaunay");
        let retry = StepParams { algorithm3d: 1, ..params.clone() };
        std::fs::write(dir.join("params.json"), serde_json::to_string_pretty(&retry)?)?;
        run_python(&py, prefix.as_deref(), dir, "mesh_step.py", "params.json", "mesh.log", "MESH_OK", "gmsh meshing of the CAD surface (Delaunay retry)")
            .map_err(|e2| anyhow::anyhow!("{e}\n{e2}"))?;
    }
    let mut stats: MeshStats = serde_json::from_str(&std::fs::read_to_string(&params.stats_json)?).context("bad mesh_stats.json")?;
    mesh::record_level(&mut stats, &su2, Path::new(&params.stats_json), opt.size_factor, params.length);
    mesh::write_stamp(&stamp_path, &hash, &stats, None)?;
    Ok((stats, hash, false, None))
}

/// The record, in the mesh directory of a Mach number, of a request of the fin-tip edge refinement that fell back to the
/// unrefined mesh: the same request (hash) is not tried again with the same gmsh and the same classification of the failures
/// ([`tip_edges::CLASSIFIER_VERSION`]); another gmsh version or classification tries it again.
const TIP_FALLBACK: &str = "tip_fallback.json";

#[derive(Serialize, Deserialize)]
struct TipFallback {
    hash: String,
    /// The version line of the gmsh python the attempts ran with.
    #[serde(default)]
    gmsh: Option<String>,
    #[serde(default)]
    classifier: u32,
    record: tip_edges::TipRecord,
}

impl TipFallback {
    /// Whether this record decides the request of the hash `hash` (or of one of its hashes `earlier`, a record made by an earlier
    /// version) meshed with the gmsh of `gmsh`.
    fn decides(&self, hash: &str, earlier: &[String], gmsh: Option<&str>) -> bool {
        (self.hash == hash || earlier.contains(&self.hash)) && self.gmsh.as_deref() == gmsh && self.classifier == tip_edges::CLASSIFIER_VERSION
    }
}

/// What `tip_edges.py` found in the meshed domain (`tip_edges.json`).
#[derive(Debug, Clone, Default, Deserialize)]
struct TipFound {
    #[serde(default)]
    faces: Vec<i64>,
    #[serde(default)]
    curves: Vec<i64>,
}

/// The RANS mesh of `base` (the unrefined parameters of one Mach number) with the fin-tip edge refinement `req` (see
/// [`crate::tip_edges`]): the refined mesh when it was made before for the same request or one of the attempts gives a mesh
/// that passes the quality rule, otherwise the unrefined mesh of [`run_mesh`] (also when that was decided before for the same
/// request). The attempts run in `<dir>/tip/`; an accepted mesh is moved into `dir`. Returns the statistics with the record
/// of the refinement, the hash of the mesh that is in `dir` (of the request for a refined mesh, of the unrefined parameters
/// otherwise, so that cases solved on the unrefined mesh are shared) and whether it was cached.
fn run_tip_mesh(opt: &CfdOptions, dir: &Path, base: &StepParams, req: &tip_edges::TipRefine, bytes: &[u8]) -> Result<Meshed> {
    let requested = StepParams { tip_refine: Some(req.clone()), ..base.clone() };
    let (hash, earlier) = (step_mesh_hash(&requested, bytes), earlier_mesh_keys(&requested, bytes, dir));
    let su2 = dir.join("mesh.su2");
    let stamp_path = dir.join("mesh.json");
    let refined = |s: &MeshStats| s.tip_refinement.as_ref().is_some_and(|t| t.applied());
    if let Some((mut stats, previous)) = stored_mesh(&stamp_path, &su2, &hash, &earlier, refined) {
        if mesh::record_level(&mut stats, &su2, Path::new(&base.stats_json), opt.size_factor, base.length) {
            mesh::write_stamp(&stamp_path, &hash, &stats, previous.as_deref())?;
        }
        return Ok((stats, hash, true, previous));
    }
    // A remembered fallback decides only for the gmsh it was made with, so the gmsh python is probed, and that probe alone: the
    // other tools are probed only when a mesh is built (the attempts below, or `run_mesh` when the unrefined mesh is missing).
    let fallback_path = dir.join(TIP_FALLBACK);
    if let Some(fb) = std::fs::read_to_string(&fallback_path).ok().and_then(|t| serde_json::from_str::<TipFallback>(&t).ok()) {
        let gmsh = tools::probe_gmsh(tools::resolve_prefix(opt).as_deref(), &[]);
        if gmsh.ok() && fb.decides(&hash, &earlier, gmsh.version.as_deref()) {
            let (mut stats, h0, cached, previous) = run_mesh(opt, dir, base, bytes)?;
            stats.tip_refinement = Some(fb.record);
            return Ok((stats, h0, cached, previous));
        }
    }
    let tools = tools::check_tools(opt, &[]);
    if !tools.gmsh.ok() {
        bail!("{}", crate::not_installed_message(&tools, opt));
    }
    let gmsh = tools.gmsh.version.clone();
    let tdir = dir.join("tip");
    std::fs::create_dir_all(&tdir).with_context(|| format!("cannot create {}", tdir.display()))?;
    let (py, prefix) = (tools.gmsh.path.clone().context("no python with gmsh")?, tools.prefix.clone());
    std::fs::write(tdir.join("mesh_step.py"), tip_edges::mesh_script(SCRIPT))?;
    std::fs::write(tdir.join("su2_writer.py"), mesh::WRITER)?;
    wake_box::write_scripts(&tdir, base.wake.as_ref())?;
    std::fs::write(tdir.join("tip_edges.py"), tip_edges::SCRIPT)?;
    let path = |n: &str| tdir.join(n).display().to_string();
    let attempt_params = |a: &tip_edges::Attempt| StepParams {
        tip_refine: Some(tip_edges::TipRefine { size: a.size, ..req.clone() }),
        algorithm3d: a.algorithm3d,
        out_su2: path("mesh.su2"),
        stats_json: path("mesh_stats.json"),
        ..base.clone()
    };
    // The boxes of the SICN criterion, from the layer of the refined mesh (the unrefined mesh is judged in the same boxes).
    let top_size = base.bl.as_ref().map_or(base.wall_size, |b| b.top_size);
    let zone = |stats: &MeshStats| tip_edges::zone_boxes(req, stats.bl_thickness, base.wall_size, base.growth, top_size);
    type Attempted = (MeshStats, TipFound, (f64, usize));
    let run = |a: &tip_edges::Attempt| -> std::result::Result<Attempted, (String, tip_edges::Failure)> {
        let other = |e: String| (e, tip_edges::Failure::Other);
        let p = attempt_params(a);
        for n in ["params_retry.json", "mesh.su2", "mesh_stats.json", "tip_edges.json"] {
            let _ = std::fs::remove_file(tdir.join(n));
        }
        let pj = serde_json::to_string_pretty(&p).map_err(|e| other(e.to_string()))?;
        std::fs::write(tdir.join("params.json"), pj).map_err(|e| other(e.to_string()))?;
        let what = "gmsh meshing of the CAD surface with the fin-tip edge refinement";
        run_python(&py, prefix.as_deref(), &tdir, "mesh_step.py", "params.json", "mesh.log", "MESH_OK", what).map_err(|e| {
            let msg = format!("{e:#}");
            let log = std::fs::read_to_string(tdir.join("mesh.log")).unwrap_or_default();
            let kind = tip_edges::classify_failure(&msg, &log);
            (msg, kind)
        })?;
        let text = std::fs::read_to_string(&p.stats_json).map_err(|e| other(format!("cannot read {}: {e}", p.stats_json)))?;
        let mut stats: MeshStats = serde_json::from_str(&text).map_err(|e| other(format!("bad mesh_stats.json: {e}")))?;
        mesh::record_level(&mut stats, &tdir.join("mesh.su2"), Path::new(&p.stats_json), opt.size_factor, p.length);
        let found = std::fs::read_to_string(tdir.join("tip_edges.json")).ok().and_then(|t| serde_json::from_str(&t).ok()).unwrap_or_default();
        let tips =
            crate::size_bands::tet_sicn_min_in(&tdir.join("mesh.su2"), &zone(&stats)).map_err(|e| other(format!("cannot read the refined mesh: {e:#}")))?;
        Ok((stats, found, tips))
    };
    // The unrefined mesh, when the SICN comparison needs it, and the rule metrics of the refined mesh that came out.
    let mut unrefined: Option<Meshed> = None;
    let mut judged: Option<(Option<tip_edges::RuleMetrics>, usize, TipFound)> = None;
    let judge = |(stats, found, tips): &Attempted| -> std::result::Result<(), String> {
        judged = Some((None, stats.cells, found.clone()));
        if found.curves.is_empty() {
            return Err("the tip faces of the shape are not found in the meshed domain".into());
        }
        let (mut metrics, mut verdict) = tip_edges::judge(stats, *tips, None);
        if verdict == tip_edges::Verdict::NeedsUnrefined {
            if unrefined.is_none() {
                let u = run_mesh(opt, dir, base, bytes).map_err(|e| format!("the mesh without the refinement (for the SICN comparison) failed: {e:#}"))?;
                unrefined = Some(u);
            }
            let sicn = crate::size_bands::tet_sicn_min_in(&dir.join("mesh.su2"), &zone(stats))
                .map_err(|e| format!("cannot read the mesh without the refinement: {e:#}"))?;
            (metrics, verdict) = tip_edges::judge(stats, *tips, (sicn.1 > 0).then_some(sicn.0));
        }
        judged = Some((metrics, stats.cells, found.clone()));
        match verdict {
            tip_edges::Verdict::Pass => Ok(()),
            tip_edges::Verdict::Fail(why) => Err(why),
            tip_edges::Verdict::NeedsUnrefined => {
                Err("the SICN near the tips is below the floor and the mesh without the refinement has no tetrahedron there to compare with".into())
            }
        }
    };
    let mut log = Vec::new();
    let end = tip_edges::run_chain(req.size, run, judge, &mut log);
    let (metrics, cells, found) = judged.map_or((None, None, TipFound::default()), |(m, c, f)| (m, Some(c), f));
    let mut record = tip_edges::TipRecord {
        requested_size: Some(req.size),
        tip_faces: req.faces.len(),
        faces_meshed: found.faces.len(),
        curves: found.curves.len(),
        attempts: log,
        rule: metrics,
        cells_refined: cells,
        cells_unrefined: unrefined.as_ref().map(|u| u.0.cells),
        ..Default::default()
    };
    match end {
        tip_edges::ChainEnd::Accepted { attempt, mesh: (mut stats, _, _) } => {
            record.status = tip_edges::TipStatus::Applied;
            record.size = Some(attempt.size);
            stats.tip_refinement = Some(record);
            let _ = std::fs::remove_file(&stamp_path);
            std::fs::rename(tdir.join("mesh.su2"), &su2).with_context(|| format!("cannot move the refined mesh to {}", su2.display()))?;
            for n in ["mesh.log", "tip_edges.json"] {
                let _ = std::fs::copy(tdir.join(n), dir.join(n));
            }
            let used = StepParams { out_su2: base.out_su2.clone(), stats_json: base.stats_json.clone(), ..attempt_params(&attempt) };
            std::fs::write(dir.join("params.json"), serde_json::to_string_pretty(&used)?)?;
            let mut written =
                std::fs::read_to_string(tdir.join("mesh_stats.json")).ok().and_then(|t| serde_json::from_str::<serde_json::Value>(&t).ok()).unwrap_or_default();
            if let Some(o) = written.as_object_mut() {
                o.insert("tip_refinement".into(), serde_json::to_value(&stats.tip_refinement)?);
            }
            std::fs::write(&base.stats_json, serde_json::to_string_pretty(&written)?)?;
            mesh::write_stamp(&stamp_path, &hash, &stats, None)?;
            Ok((stats, hash, false, None))
        }
        tip_edges::ChainEnd::Fallback(reason) => {
            record.status = tip_edges::TipStatus::Fallback;
            record.reason = Some(reason);
            let _ = std::fs::remove_file(tdir.join("mesh.su2"));
            let (mut stats, h0, cached, previous) = match unrefined {
                Some(u) => u,
                None => run_mesh(opt, dir, base, bytes)?,
            };
            record.cells_unrefined = Some(stats.cells);
            let fb = TipFallback { hash, gmsh, classifier: tip_edges::CLASSIFIER_VERSION, record: record.clone() };
            std::fs::write(&fallback_path, serde_json::to_string_pretty(&fb)?)?;
            stats.tip_refinement = Some(record);
            Ok((stats, h0, cached, previous))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::SurfaceKind;
    use crate::test_tmp::TempDir;

    /// `symmetry_tolerance` of `mesh_step.py` (the script imports gmsh, so the two rule lines are run on their own).
    #[test]
    fn symmetry_tolerance_follows_the_self_projection_error() {
        let Ok(py) = std::process::Command::new("python3").arg("--version").output() else { return };
        if !py.status.success() {
            return;
        }
        let code = r#"
import ast, sys
src = open(sys.argv[1]).read()
keep = [n for n in ast.parse(src).body if (isinstance(n, ast.Assign) and getattr(n.targets[0], "id", "") == "SYM_SELF_FACTOR") or (isinstance(n, ast.FunctionDef) and n.name == "symmetry_tolerance")]
ns = {}
exec(compile(ast.Module(keep, []), "rule", "exec"), ns)
f = ns["symmetry_tolerance"]
print(f(float(sys.argv[2]), float(sys.argv[3])))
"#;
        let dir = TempDir::new("symtol");
        std::fs::create_dir_all(&dir).unwrap();
        let script = dir.join("mesh_step.py");
        std::fs::write(&script, SCRIPT).unwrap();
        let tol = |base: f64, self_err: f64| -> f64 {
            let o = std::process::Command::new("python3").args(["-c", code]).arg(&script).arg(base.to_string()).arg(self_err.to_string()).output().unwrap();
            String::from_utf8_lossy(&o.stdout).trim().parse().unwrap_or_else(|_| panic!("{}", String::from_utf8_lossy(&o.stderr)))
        };
        let l = 0.3;
        let base = symmetry::SYMMETRY_TOL * l;
        // Exact projection: the requested tolerance. Basic Finner (self error 6e-7 m): raised above it. Never below it.
        assert_eq!(tol(base, 0.0), base);
        assert_eq!(tol(base, 1e-8), base);
        assert!(tol(base, 6e-7) >= 4.0 * 6e-7 && tol(base, 6e-7) > base);
        // Still far below a rail button / lug offset (millimetres), so asymmetric shapes stay rejected.
        assert!(tol(base, 6e-7) < 1e-4 * l);
    }

    fn sample_geom() -> Geometry {
        use geom::sample::SampleRocket;
        geom::extract(&SampleRocket::default().mesh(), &geom::ExtractOptions::default()).unwrap()
    }

    #[test]
    fn affine_matches_the_stl_transform() {
        let raw = geom::sample::SampleRocket::default().mesh();
        let g = sample_geom();
        let a = cfd_affine(&g);
        let cfd = crate::surface::to_cfd_frame(&raw[..50], &g);
        for (t, c) in raw[..50].iter().zip(&cfd) {
            for (v, w) in t.iter().zip(c) {
                let p = Vec3::new(
                    a[0] * v.x + a[1] * v.y + a[2] * v.z + a[3],
                    a[4] * v.x + a[5] * v.y + a[6] * v.z + a[7],
                    a[8] * v.x + a[9] * v.y + a[10] * v.z + a[11],
                );
                assert!((p - *w).norm() < 1e-12, "{p:?} {w:?}");
            }
        }
        // A rotation (determinant +1), so the shape is not mirrored.
        let det = a[0] * (a[5] * a[10] - a[6] * a[9]) - a[1] * (a[4] * a[10] - a[6] * a[8]) + a[2] * (a[4] * a[9] - a[5] * a[8]);
        assert!((det - 1.0).abs() < 1e-12);
    }

    #[test]
    fn base_rule_and_min_size() {
        let (l, tol) = (1.5, 1.5e-4);
        assert!(is_base_face(1.5, true, 1.0, l, tol));
        assert!(is_base_face(1.5 + 0.5 * tol, true, -0.95, l, tol));
        // Not planar, or not facing along x, or ahead of the base: wall.
        assert!(!is_base_face(1.5, false, 1.0, l, tol));
        assert!(!is_base_face(1.5, true, 0.5, l, tol));
        assert!(!is_base_face(1.2, true, 1.0, l, tol));
        // Aft of the base plane (fairing, nozzle): base whatever the shape.
        assert!(is_base_face(1.6, false, 0.0, l, tol));
        assert!((min_size(0.002, 0.005) - 0.005 / 8.0).abs() < 1e-15);
        assert!((min_size(0.01, 0.005) - 0.0025).abs() < 1e-15);
        assert!((min_size(1.0, 0.005) - 0.005).abs() < 1e-15);
        assert!((min_size(f64::INFINITY, 0.005) - 0.005).abs() < 1e-15);
        assert!((registration_threshold(0.002, 1.8) - 0.018).abs() < 1e-15 && (registration_threshold(0.02, 1.0) - 0.04).abs() < 1e-15);
    }

    #[test]
    fn units_are_read_from_step_and_iges_headers() {
        let si = b"DATA;\n#346 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n#347 = ( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) );";
        assert_eq!(file_unit_metres("step", si), Some(0.001));
        let m = b"#5=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));";
        assert_eq!(file_unit_metres("step", m), Some(1.0));
        let inch = b"#10=(CONVERSION_BASED_UNIT('INCH',#11)LENGTH_UNIT()NAMED_UNIT(#12));\n#13=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));";
        assert_eq!(file_unit_metres("step", inch), Some(0.0254));
        assert_eq!(file_unit_metres("step", b"no units here"), None);
        assert_eq!(file_unit_metres("brep", si), None);
        // IGES global section: parameter 14 is the units flag (2 = mm, 6 = m, 1 = inch).
        let iges = |flag: u32| {
            let g = format!(
                "1H,,1H;,4Hpart,8Hpart.igs,6Hsystem,3H1.0,32,38,6,308,15,4Hpart,1.,{flag},2HMM,1,0.01,15H20250101.000000,1E-06,1000.,6Hauthor,3Horg,11,0;"
            );
            let mut text = format!("{:<72}S      1\n", "start");
            for (k, chunk) in g.as_bytes().chunks(72).enumerate() {
                text += &format!("{:<72}G{:>7}\n", std::str::from_utf8(chunk).unwrap(), k + 1);
            }
            text
        };
        assert_eq!(file_unit_metres("iges", iges(2).as_bytes()), Some(0.001));
        assert_eq!(file_unit_metres("iges", iges(6).as_bytes()), Some(1.0));
        assert_eq!(file_unit_metres("iges", iges(1).as_bytes()), Some(0.0254));
        // Override: step_unit / declared unit; BREP has none (metres); STEP without a declaration cannot be overridden.
        let p = Path::new("x.step");
        assert_eq!(unit_scale(StepUnit::Auto, "step", Some(0.001), p).unwrap(), 1.0);
        assert!((unit_scale(StepUnit::Mm, "step", Some(1.0), p).unwrap() - 0.001).abs() < 1e-15);
        assert!((unit_scale(StepUnit::In, "brep", None, p).unwrap() - 0.0254).abs() < 1e-15);
        assert!(unit_scale(StepUnit::Mm, "step", None, p).unwrap_err().to_string().contains("cannot be overridden"));
        assert_eq!(cad_format(Path::new("a/b.STP")), Some("step"));
        assert_eq!(cad_format(Path::new("b.igs")), Some("iges"));
        assert_eq!(cad_format(Path::new("b.brep")), Some("brep"));
        assert_eq!(cad_format(Path::new("b.stl")), None);
    }

    /// Closed outward box.
    fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Vec<Triangle> {
        let p = |i: usize, j: usize, k: usize| Vec3::new([lo[0], hi[0]][i], [lo[1], hi[1]][j], [lo[2], hi[2]][k]);
        let quad = |a: Vec3, b: Vec3, c: Vec3, d: Vec3| vec![[a, b, c], [a, c, d]];
        let mut t = Vec::new();
        t.extend(quad(p(0, 0, 0), p(0, 1, 0), p(0, 1, 1), p(0, 0, 1)));
        t.extend(quad(p(1, 0, 0), p(1, 0, 1), p(1, 1, 1), p(1, 1, 0)));
        t.extend(quad(p(0, 0, 0), p(0, 0, 1), p(1, 0, 1), p(1, 0, 0)));
        t.extend(quad(p(0, 1, 0), p(1, 1, 0), p(1, 1, 1), p(0, 1, 1)));
        t.extend(quad(p(0, 0, 0), p(1, 0, 0), p(1, 1, 0), p(0, 1, 0)));
        t.extend(quad(p(0, 0, 1), p(0, 1, 1), p(1, 1, 1), p(1, 0, 1)));
        t
    }

    /// Refines every triangle into four, `n` times (dense samples on the faces).
    fn refine(t: &[Triangle], n: usize) -> Vec<Triangle> {
        let mut out = t.to_vec();
        for _ in 0..n {
            out = out
                .iter()
                .flat_map(|t| {
                    let (a, b, c) = (t[0], t[1], t[2]);
                    let (ab, bc, ca) = ((a + b) * 0.5, (b + c) * 0.5, (c + a) * 0.5);
                    [[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]]
                })
                .collect();
        }
        out
    }

    #[test]
    fn registration_accepts_step_only_details_and_buried_stl_shells() {
        // "Rocket" body 1 m x 0.1 x 0.1; the STL has a fin box reaching into the body (buried part), the STEP a lug.
        let body = refine(&cuboid([0.0, -0.05, -0.05], [1.0, 0.05, 0.05]), 3);
        let mut stl = body.clone();
        stl.extend(refine(&cuboid([0.7, -0.01, -0.04], [0.9, 0.01, 0.1]), 2));
        let mut step = body.clone();
        step.extend(refine(&cuboid([0.4, 0.05, -0.005], [0.45, 0.06, 0.005]), 2));
        // The part of the fin outside the body is in the STEP too.
        step.extend(refine(&cuboid([0.7, -0.01, 0.05], [0.9, 0.01, 0.1]), 2));
        let r = register(&stl, &step, 0.002, 1.0);
        assert!(r.ok(), "{:?}\n{}", r.problems, r.summary());
        assert!(r.stl_buried_fraction > 0.0 && r.stl_buried_fraction < 0.25, "{}", r.stl_buried_fraction);
        assert!(r.stl_to_step.max < r.detail_threshold, "{}", r.summary());
        assert!(r.step_only_regions >= 1 && r.step_only_area > 0.0, "{}", r.summary());
    }

    #[test]
    fn registration_names_units_orientation_and_revision() {
        let body = refine(&cuboid([0.0, -0.05, -0.05], [1.0, 0.05, 0.05]), 2);
        // Millimetres read as metres: 1000 times too large.
        let big: Vec<Triangle> = body.iter().map(|t| t.map(|v| v * 1000.0)).collect();
        let r = register(&body, &big, 0.002, 1.0);
        assert!(!r.ok());
        assert!(r.hint.as_deref().unwrap().contains("units") && r.hint.as_deref().unwrap().contains("millimetres"), "{:?}", r.hint);
        let e = r.check(Path::new("rocket.step")).unwrap_err().to_string();
        assert!(e.contains("does not describe the same rocket") && e.contains("offsets STEP - STL") && e.contains("step_unit"), "{e}");
        // Metres read as millimetres.
        let small: Vec<Triangle> = body.iter().map(|t| t.map(|v| v * 0.001)).collect();
        assert!(register(&body, &small, 0.002, 1.0).hint.unwrap().contains("units"));
        // Nose pointing the other way: the shape lies at x in -1..0.
        let flipped: Vec<Triangle> = body.iter().map(|t| t.map(|v| Vec3::new(-v.x, -v.y, v.z))).collect();
        let r = register(&body, &flipped, 0.002, 1.0);
        assert!(!r.ok() && r.problems.iter().any(|p| p.contains("nose tips")), "{:?}", r.problems);
        assert!(r.hint.as_deref().unwrap().contains("orientation"), "{:?}", r.hint);
        // A different revision: a body 3 cm fatter.
        let fat = refine(&cuboid([0.0, -0.08, -0.08], [1.0, 0.08, 0.08]), 2);
        assert!(!register(&body, &fat, 0.002, 1.0).ok());
        // A shorter STEP: the STL sticks out.
        let short = refine(&cuboid([0.0, -0.05, -0.05], [0.9, 0.05, 0.05]), 2);
        let r = register(&body, &short, 0.002, 1.0);
        assert!(!r.ok() && r.problems.iter().any(|p| p.contains("extends beyond")), "{:?}", r.problems);
    }

    #[test]
    fn inside_test_of_a_box() {
        let b = refine(&cuboid([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]), 2);
        let t = InsideTest::new(&b);
        assert!(t.inside(Vec3::new(0.5, 0.5, 0.5)) && t.inside(Vec3::new(0.01, 0.25, 0.75)));
        assert!(!t.inside(Vec3::new(1.5, 0.5, 0.5)) && !t.inside(Vec3::new(-0.5, 0.5, 0.5)) && !t.inside(Vec3::new(0.5, 1.5, 0.5)));
    }

    fn params() -> StepParams {
        let o = CfdOptions { surface: SurfaceKind::Step, step_file: "r.step".into(), base_treatment: Some(BaseTreatment::Flat), ..Default::default() };
        base_params(&o, &sample_geom(), Path::new("/w"), 4, 1.0, "flat")
    }

    /// Parameters of the default options and of a RANS run at the sample rocket, as the scripts read them: the digest of the
    /// serialised parameters of both modes, as the hashes read them ([`keyed`], the numbers rounded), and the mesh and prepare
    /// hashes. Update the values only when a change of the CAD mesh of an existing configuration is intended. The unrounded
    /// numbers differ in the last digits between machines (the math library, fused multiply-adds), so neither they nor the
    /// earlier forms of the hashes are pinned.
    #[test]
    fn step_inputs_of_the_default_options_are_pinned() {
        let g = sample_geom();
        let atm = aero::atmosphere::AtmosphereModel::default().at(0.0);
        // The path of the CAD file is made absolute against the working directory, so it is left out of the digest.
        let digest = |p: &StepParams| hash_parts(&[crate::case::hash_json(&StepParams { step_file: String::new(), ..keyed(p) }).as_bytes()]);
        let euler = CfdOptions { surface: SurfaceKind::Step, step_file: "r.step".into(), base_treatment: Some(BaseTreatment::Fairing), ..Default::default() };
        let rans = CfdOptions { surface: SurfaceKind::Step, step_file: "r.step".into(), ..CfdOptions::rans() };
        let mut cases = Vec::new();
        for (name, o) in [
            ("euler", euler.clone()),
            ("euler_wall4", CfdOptions { wall_size: 0.004, ..euler }),
            ("rans", rans.clone()),
            ("rans_wall3", CfdOptions { wall_size: 0.003, ..rans }),
        ] {
            let mut p = base_params(&o, &g, Path::new("/w"), 4, 1.0, "fairing");
            let prepare = digest(&p);
            // The mesh mode as `ensure_mesh_step` fills it in.
            p.mode = "mesh".into();
            p.min_size = min_size(0.001, o.wall_size);
            if o.model == FlowModel::Rans {
                p.bl = Some(step_bl(&o, &g, &atm, 2.0));
            }
            let hashes = [step_mesh_hash(&p, b"x"), prepare_hash(&p, b"x")];
            cases.push((name, prepare, digest(&p), hashes));
        }
        // The rounded digests of both modes and the mesh and prepare hashes.
        let want = [
            ("euler", "bff32a7d9bdcd589", "c57e76386e79b061", ["b69dd4a720b886fb", "1c42c66e0b8472ac"]),
            ("euler_wall4", "71db7280b1e9e5fa", "fd557b86bcfc0262", ["07069ac72730149c", "11d02b0c0a6c4827"]),
            ("rans", "4f4bf3d78a867b57", "6c373896b25367a4", ["20ff9e4bce2fe8bc", "11d02b0c0a6c4827"]),
            ("rans_wall3", "61ea8b6463a8ca93", "ba2ff14d82d9af0a", ["ab837ccfccf80112", "11d02b0c0a6c4827"]),
        ];
        assert_eq!(cases.len(), want.len());
        for ((n, a, b, h), (wn, wa, wb, wh)) in cases.iter().zip(want) {
            assert_eq!((*n, a.as_str(), b.as_str(), h.each_ref().map(|s| s.as_str())), (wn, wa, wb, wh), "{n}");
        }
    }

    #[test]
    fn a_step_rans_mesh_depends_on_its_own_mach_number_and_not_on_the_others_of_the_run() {
        let g = sample_geom();
        let atm = aero::atmosphere::AtmosphereModel::default().at(0.0);
        let rans = |machs: &[f64]| CfdOptions { surface: SurfaceKind::Step, step_file: "r.step".into(), machs: machs.to_vec(), ..CfdOptions::rans() };
        // The mesh mode as `ensure_mesh_step` fills it in, for the Mach number `m` into the directory `mdir`.
        let mesh_mode = |o: &CfdOptions, mdir: &str, m: f64| {
            let mut p = base_params(o, &g, Path::new("/w/mesh"), 4, 1.0, "none");
            p.mode = "mesh".into();
            p.min_size = min_size(0.001, o.wall_size);
            p.meshed = "half".into();
            mach_params(&p, Path::new(mdir), o, &g, &atm, m, false)
        };
        let (alone, three) = (rans(&[1.832]), rans(&[1.832, 2.375, 3.147]));
        let a = mesh_mode(&alone, "/w/mesh-M1.832", 1.832);
        let b = mesh_mode(&three, "/w/mesh-M1.832", 1.832);
        assert_eq!(step_mesh_hash(&a, b"x"), step_mesh_hash(&b, b"x"));
        assert_eq!(serde_json::to_string(&a).unwrap(), serde_json::to_string(&b).unwrap());
        // Another Mach number of the run: its own layer, hash and output; the shared import is the same.
        let c = mesh_mode(&three, "/w/mesh-M2.375", 2.375);
        assert_ne!(step_mesh_hash(&a, b"x"), step_mesh_hash(&c, b"x"));
        assert!(c.bl.as_ref().unwrap().first_height < a.bl.as_ref().unwrap().first_height);
        assert!(c.out_su2 == "/w/mesh-M2.375/mesh.su2" && c.stats_json == "/w/mesh-M2.375/mesh_stats.json", "{} {}", c.out_su2, c.stats_json);
        assert!(c.prepared_brep == a.prepared_brep && c.prepared_brep == "/w/mesh/step_prepared.brep");
        assert_eq!(prepare_hash(&a, b"x"), prepare_hash(&c, b"x"));
        // The layer is that of `step_bl` (CAD edges not blunted), at the Mach number of the mesh.
        assert_eq!(serde_json::to_string(c.bl.as_ref().unwrap()).unwrap(), serde_json::to_string(&step_bl(&three, &g, &atm, 2.375)).unwrap());
        assert!(step_bl(&three, &g, &atm, 2.375).edge_blunt == 0.0 && step_bl(&three, &g, &atm, 2.375).retry.as_ref().unwrap().edge_blunt == 0.0);
        // Euler: no layer, and the Mach number plays no part.
        let euler = CfdOptions { surface: SurfaceKind::Step, step_file: "r.step".into(), base_treatment: Some(BaseTreatment::Flat), ..Default::default() };
        let (e1, e2) = (mesh_mode(&euler, "/w/mesh", 0.8), mesh_mode(&euler, "/w/mesh", 2.0));
        assert!(e1.bl.is_none() && step_mesh_hash(&e1, b"x") == step_mesh_hash(&e2, b"x") && e1.out_su2 == "/w/mesh/mesh.su2");
    }

    #[test]
    fn size_factor_scales_the_cad_mesh_sizes_and_not_the_gates() {
        let g = sample_geom();
        let o = |f: f64| CfdOptions {
            surface: SurfaceKind::Step,
            step_file: "r.step".into(),
            base_treatment: Some(BaseTreatment::Flat),
            size_factor: f,
            ..Default::default()
        };
        let base = base_params(&o(1.0), &g, Path::new("/w"), 4, 1.0, "flat");
        for f in [0.5, 0.794, 2.0] {
            let p = base_params(&o(f), &g, Path::new("/w"), 4, 1.0, "flat");
            assert!((p.wall_size / (f * base.wall_size) - 1.0).abs() < 1e-12);
            assert!((p.max_size / (f * base.max_size) - 1.0).abs() < 1e-12);
            assert!(((p.growth - 1.0) / (f * (base.growth - 1.0)) - 1.0).abs() < 1e-12);
            assert!((p.min_size / (f * base.min_size) - 1.0).abs() < 1e-12);
            assert_eq!(p.curvature_elements, mesh::scaled_curvature_elements(24, f));
            assert_eq!((p.farfield_radius, p.center_x, p.length), (base.farfield_radius, base.center_x, base.length));
            // The fin refinement scales with the wall size, so it is on or off for every level together.
            let (fr, fb) = (p.fin_refine.clone().unwrap(), base.fin_refine.clone().unwrap());
            assert!((fr.fin_size / (f * fb.fin_size) - 1.0).abs() < 1e-12 && fr.span == fb.span && fr.profile == fb.profile);
            // The tessellation of the import is as fine as the finest level needs, clamped as before.
            let l = g.length;
            assert_eq!(p.tess_size, (2.0 * p.wall_size).clamp(l / 1000.0, l / 300.0));
        }
        // The smallest size of the import: the unscaled value times the factor, whichever of the three terms decides it.
        let w = 0.004;
        for feature in [1e-4, 0.01, f64::NAN] {
            let m = min_size(feature, w);
            assert!(m >= w / MIN_SIZE_DIVISOR && m <= w);
            assert!((CfdOptions { wall_size: w, size_factor: 0.63, ..Default::default() }.level_length(m) / (0.63 * m) - 1.0).abs() < 1e-15);
        }
        // The registration and detail thresholds are functions of the wall size of the options.
        assert_eq!(registration_threshold(w, 1.6), (2.0 * w).max(0.016));
        assert_eq!(detail_threshold(w, 1.6), w.max(0.0032));
    }

    #[test]
    fn the_hashes_do_not_see_the_last_digits_of_the_geometry() {
        // The length, the transform and the sizes come out of the extraction, whose last bit depends on the machine.
        let p = params();
        let up = |x: f64| f64::from_bits(x.to_bits() + 1);
        let mut q = StepParams { length: up(p.length), center_x: up(p.center_x), base_tol: up(p.base_tol), ..p.clone() };
        q.affine[0] = up(q.affine[0]);
        assert!(q.length != p.length && q.affine[0] != p.affine[0]);
        assert_eq!(prepare_hash(&p, b"a"), prepare_hash(&q, b"a"));
        assert_eq!(step_mesh_hash(&p, b"a"), step_mesh_hash(&q, b"a"));
        // A difference in the tenth digit is another shape.
        let r = StepParams { length: p.length * (1.0 + 1e-9), ..p.clone() };
        assert_ne!(prepare_hash(&p, b"a"), prepare_hash(&r, b"a"));
        assert_ne!(step_mesh_hash(&p, b"a"), step_mesh_hash(&r, b"a"));
    }

    /// `params()` with a zero entry of the transform as one machine computes it (a residue of 1.93e-18), and the index of that entry.
    fn params_with_residue() -> (StepParams, usize) {
        let mut p = params();
        let zero = p.affine.iter().position(|v| v.abs() < AFFINE_ZERO).expect("a zero entry of the rotation");
        p.affine[zero] = 1.93e-18;
        (p, zero)
    }

    #[test]
    fn the_zero_entries_of_the_transform_enter_the_hashes_as_zero() {
        // A zero entry of the rotation comes out as a residue whose size and sign depend on the machine, or as a negative zero.
        let (p, zero) = params_with_residue();
        let with = |v: f64| StepParams {
            affine: {
                let mut a = p.affine;
                a[zero] = v;
                a
            },
            ..p.clone()
        };
        let want = (prepare_hash(&with(0.0), b"a"), step_mesh_hash(&with(0.0), b"a"));
        for v in [-0.0, 1.93e-18, -3.06e-18, 9e-13] {
            assert_eq!((prepare_hash(&with(v), b"a"), step_mesh_hash(&with(v), b"a")), want, "{v}");
        }
        // An entry of 1e-6 is a rotation, not a residue.
        assert_ne!(step_mesh_hash(&with(1e-6), b"a"), want.1);
    }

    #[test]
    fn a_stamp_written_with_an_earlier_key_on_this_machine_is_taken_and_written_again() {
        let dir = TempDir::new("step_earlier_key");
        let (p, _) = params_with_residue();
        let (hash, earlier) = (prepare_hash(&p, b"a"), earlier_prepare_keys(&p, b"a", &dir));
        // The key with the residue of the transform (rounded) and the unrounded key.
        assert_eq!(earlier.len(), 2);
        let stamp = dir.join("step_prepare.json");
        for old in &earlier {
            assert_ne!(old, &hash);
            std::fs::write(&stamp, old).unwrap();
            assert!(under_key(&stamp, &hash, &earlier));
            assert_eq!(std::fs::read_to_string(&stamp).unwrap(), hash);
            assert!(under_key(&stamp, &hash, &earlier));
        }
        std::fs::write(&stamp, "0123456789abcdef").unwrap();
        assert!(!under_key(&stamp, &hash, &earlier) && !under_key(&dir.join("missing.json"), &hash, &earlier));
    }

    #[test]
    fn a_mesh_stamped_with_an_earlier_hash_on_this_machine_is_taken_and_stamped_again() {
        let dir = TempDir::new("step_earlier_stamp");
        let (p, _) = params_with_residue();
        let (hash, earlier) = (step_mesh_hash(&p, b"x"), earlier_mesh_keys(&p, b"x", &dir));
        assert_eq!(earlier.len(), 2);
        let (stamp, su2) = (dir.join("mesh.json"), dir.join("mesh.su2"));
        let stats = MeshStats { nodes: 7, ..Default::default() };
        for old in &earlier {
            assert_ne!(old, &hash);
            let _ = std::fs::remove_file(&su2);
            mesh::write_stamp(&stamp, old, &stats, None).unwrap();
            // No mesh file: nothing to take.
            assert!(stored_mesh(&stamp, &su2, &hash, &earlier, |_| true).is_none());
            std::fs::write(&su2, "fake").unwrap();
            let (s, previous) = stored_mesh(&stamp, &su2, &hash, &earlier, |_| true).expect("taken");
            assert_eq!((s.nodes, previous.as_deref()), (7, Some(old.as_str())));
            let st: mesh::Stamp = serde_json::from_str(&std::fs::read_to_string(&stamp).unwrap()).unwrap();
            assert_eq!((st.hash.as_str(), st.previous.as_deref()), (hash.as_str(), Some(old.as_str())));
            // Taken again from the new stamp, the earlier hash still known; a mesh the caller does not take is not.
            assert_eq!(stored_mesh(&stamp, &su2, &hash, &earlier, |_| true).unwrap().1.as_deref(), Some(old.as_str()));
            assert!(stored_mesh(&stamp, &su2, &hash, &earlier, |_| false).is_none());
        }
        // A stamp of another hash is not taken.
        mesh::write_stamp(&stamp, "0123456789abcdef", &stats, None).unwrap();
        assert!(stored_mesh(&stamp, &su2, &hash, &earlier, |_| true).is_none());
    }

    #[test]
    fn a_mesh_made_by_an_earlier_version_on_another_machine_is_taken_by_the_parameters_stored_with_it() {
        // The other machine computed the zero entry of the transform as 1.93e-18 and the length one bit apart; this one computes
        // -3.06e-18. Its earlier hash is not one of the parameters of this machine, but one of the parameters stored with the mesh.
        let dir = TempDir::new("step_other_machine");
        let (theirs, zero) = params_with_residue();
        let mut ours = StepParams { length: f64::from_bits(theirs.length.to_bits() + 1), ..theirs.clone() };
        ours.affine[zero] = -3.06e-18;
        let hash = step_mesh_hash(&ours, b"x");
        assert_eq!(step_mesh_hash(&theirs, b"x"), hash);
        let old = earlier_step_mesh_hashes(&theirs, b"x")[0].clone();
        assert!(!earlier_step_mesh_hashes(&ours, b"x").contains(&old));
        let (stamp, su2) = (dir.join("mesh.json"), dir.join("mesh.su2"));
        std::fs::write(&su2, "fake").unwrap();
        mesh::write_stamp(&stamp, &old, &MeshStats::default(), None).unwrap();
        assert!(stored_mesh(&stamp, &su2, &hash, &earlier_mesh_keys(&ours, b"x", &dir), |_| true).is_none());
        // Stored parameters of other settings do not stand for the mesh.
        let other = StepParams { wall_size: theirs.wall_size * 2.0, ..theirs.clone() };
        std::fs::write(dir.join("params.json"), serde_json::to_string(&other).unwrap()).unwrap();
        assert!(stored_mesh(&stamp, &su2, &hash, &earlier_mesh_keys(&ours, b"x", &dir), |_| true).is_none());
        std::fs::write(dir.join("params.json"), serde_json::to_string(&theirs).unwrap()).unwrap();
        let (_, previous) = stored_mesh(&stamp, &su2, &hash, &earlier_mesh_keys(&ours, b"x", &dir), |_| true).expect("taken");
        assert_eq!(previous.as_deref(), Some(old.as_str()));
        // The prepare stamps the same, by `prepare_params.json`.
        let (prep, prep_stamp) = (prepare_hash(&ours, b"x"), dir.join("step_prepare.json"));
        std::fs::write(&prep_stamp, &earlier_prepare_hashes(&theirs, b"x")[0]).unwrap();
        assert!(!under_key(&prep_stamp, &prep, &earlier_prepare_keys(&ours, b"x", &dir)));
        std::fs::write(dir.join("prepare_params.json"), serde_json::to_string(&theirs).unwrap()).unwrap();
        assert!(under_key(&prep_stamp, &prep, &earlier_prepare_keys(&ours, b"x", &dir)));
    }

    #[test]
    fn a_refined_mesh_made_by_an_earlier_version_on_another_machine_is_taken_although_an_attempt_made_it() {
        // The other machine refined the fin tips with the second attempt (half the edge size, Delaunay) and stored the parameters
        // of that attempt with the mesh; the stamp holds the hash of the request, with its residue of the transform.
        let dir = TempDir::new("step_other_machine_tip");
        let face = tip_edges::TipFace {
            tag: 5,
            normal: [0.0, 1.0, 0.0],
            point: [0.289, 0.045, 0.0],
            bbox: [0.27, 0.045, -0.0012, 0.3, 0.045, 0.0012],
            width: 1.26e-3,
        };
        let (base, zero) = params_with_residue();
        let theirs = StepParams { tip_refine: Some(tip_edges::request(vec![face], 0.0015)), mode: "mesh".into(), ..base };
        let attempt =
            StepParams { tip_refine: theirs.tip_refine.clone().map(|t| tip_edges::TipRefine { size: 0.00075, ..t }), algorithm3d: 1, ..theirs.clone() };
        let mut ours = theirs.clone();
        ours.affine[zero] = -3.06e-18;
        let hash = step_mesh_hash(&ours, b"x");
        assert_eq!(step_mesh_hash(&theirs, b"x"), hash);
        let (stamp, su2) = (dir.join("mesh.json"), dir.join("mesh.su2"));
        std::fs::write(&su2, "fake").unwrap();
        std::fs::write(dir.join("params.json"), serde_json::to_string(&attempt).unwrap()).unwrap();
        mesh::write_stamp(&stamp, &earlier_step_mesh_hashes(&theirs, b"x")[0], &MeshStats::default(), None).unwrap();
        assert!(stored_mesh(&stamp, &su2, &hash, &earlier_mesh_keys(&ours, b"x", &dir), |_| true).is_some());
        // A mesh of another request (another edge size) with the same attempt stored is not taken.
        let other = StepParams { tip_refine: theirs.tip_refine.clone().map(|t| tip_edges::TipRefine { size: 0.002, ..t }), ..theirs.clone() };
        mesh::write_stamp(&stamp, &earlier_step_mesh_hashes(&other, b"x")[0], &MeshStats::default(), None).unwrap();
        assert!(stored_mesh(&stamp, &su2, &hash, &earlier_mesh_keys(&ours, b"x", &dir), |_| true).is_none());
    }

    #[test]
    fn hashes_include_the_file_bytes_and_the_parameters_but_not_the_paths() {
        let p = params();
        let h = step_mesh_hash(&p, b"ISO-10303-21; one");
        assert_ne!(h, step_mesh_hash(&p, b"ISO-10303-21; two"));
        assert_ne!(prepare_hash(&p, b"a"), prepare_hash(&p, b"b"));
        // Paths, mode and threads do not change the mesh.
        let q = StepParams { step_file: "/elsewhere/r.step".into(), out_su2: "/x/mesh.su2".into(), threads: 16, mode: "mesh".into(), ..p.clone() };
        assert_eq!(h, step_mesh_hash(&q, b"ISO-10303-21; one"));
        assert_eq!(prepare_hash(&p, b"a"), prepare_hash(&q, b"a"));
        // Parameters do.
        assert_ne!(h, step_mesh_hash(&StepParams { unit_scale: 0.001, ..p.clone() }, b"ISO-10303-21; one"));
        assert_ne!(h, step_mesh_hash(&StepParams { meshed: "half".into(), ..p.clone() }, b"ISO-10303-21; one"));
        assert_ne!(
            prepare_hash(&p, b"a"),
            prepare_hash(&StepParams { fairing: Some(FairingParams { tail_fairing: 6.0, base_radius: 0.05 }), ..p.clone() }, b"a")
        );
        // The mesh parameters do not invalidate the prepared shape.
        assert_eq!(prepare_hash(&p, b"a"), prepare_hash(&StepParams { min_size: 1e-4, meshed: "half".into(), ..p.clone() }, b"a"));
    }

    #[test]
    fn params_and_script_agree() {
        let atm = aero::atmosphere::AtmosphereModel::default().at(0.0);
        let j = serde_json::to_value(StepParams { bl: Some(mesh::bl_params(&CfdOptions::rans(), &sample_geom(), &atm, 2.0)), ..params() }).unwrap();
        // Every key the scripts read from params.json (`p["..."]`) and from the layer parameters (`bl["..."]`).
        let blk = j["bl"].as_object().unwrap();
        // The extract mode (cad_input.rs) has its own parameters.
        let extract = serde_json::to_value(crate::cad_input::ExtractParams::default()).unwrap();
        let mut keys = 0;
        for (name, script) in [("mesh_step.py", SCRIPT), ("bl_layer.py", mesh::BL_LAYER)] {
            for line in script.lines() {
                for (pat, obj) in [("p[\"", j.as_object().unwrap()), ("bl[\"", blk)] {
                    let mut rest = line;
                    while let Some(i) = rest.find(pat) {
                        rest = &rest[i + pat.len()..];
                        let key = &rest[..rest.find('"').unwrap()];
                        assert!(obj.contains_key(key) || (pat == "p[\"" && extract.get(key).is_some()), "{name} reads missing key {pat}{key}");
                        keys += 1;
                    }
                }
            }
        }
        assert!(keys > 40, "{keys}");
        // The layer is the shared module, with the thickness cap of the base and the tetrahedra from top_size.
        assert!(SCRIPT.contains("import bl_layer") && !SCRIPT.contains("def wall_normals"));
        assert!(mesh::BL_LAYER.contains("bl[\"base_thickness\"]") && mesh::BL_LAYER.contains("bl[\"top_size\"]"));
        // The base rule of the script is the one of is_base_face.
        assert!(SCRIPT.contains("cx > L + base_tol or (abs(cx - L) <= base_tol and planar and abs(nx) > 0.9)"));
        assert!(SCRIPT.contains("Geometry.OCCTargetUnit\", \"M\""));
        for k in ["layers", "first_height", "thickness", "smoothing", "corner_smoothing", "junction", "fan", "retry"] {
            assert!(blk.contains_key(k), "{k}");
        }
    }

    #[test]
    fn the_tip_refinement_extends_the_script_and_the_hash_only_when_asked_for() {
        let atm = aero::atmosphere::AtmosphereModel::default().at(0.0);
        let p = StepParams { bl: Some(step_bl(&CfdOptions::rans(), &sample_geom(), &atm, 2.0)), mode: "mesh".into(), ..params() };
        // Without a request: no key in params.json and the hash of the script as it is.
        assert!(p.tip_refine.is_none() && !serde_json::to_string(&p).unwrap().contains("tip_refine"));
        let mut q = p.clone();
        for s in [&mut q.mode, &mut q.step_file, &mut q.prepared_brep, &mut q.tess_stl, &mut q.report_json, &mut q.out_su2, &mut q.stats_json] {
            s.clear();
        }
        q.threads = 0;
        let unrefined =
            hash_parts(&[b"x", crate::case::hash_json(&keyed(&q)).as_bytes(), SCRIPT.as_bytes(), mesh::BL_LAYER.as_bytes(), mesh::WRITER.as_bytes()]);
        assert_eq!(step_mesh_hash(&p, b"x"), unrefined);
        // A request: its own hash, which follows the edge size and the faces; the prepared shape does not depend on it.
        let face = tip_edges::TipFace {
            tag: 5,
            normal: [0.0, 1.0, 0.0],
            point: [0.289, 0.045, 0.0],
            bbox: [0.27, 0.045, -0.0012, 0.3, 0.045, 0.0012],
            width: 1.26e-3,
        };
        let req = tip_edges::request(vec![face.clone()], 0.0015);
        let t = StepParams { tip_refine: Some(req.clone()), ..p.clone() };
        let ht = step_mesh_hash(&t, b"x");
        assert_ne!(ht, unrefined);
        assert_ne!(ht, step_mesh_hash(&StepParams { tip_refine: Some(tip_edges::TipRefine { size: 1.4000014e-4, ..req.clone() }), ..p.clone() }, b"x"));
        assert_ne!(
            ht,
            step_mesh_hash(&StepParams { tip_refine: Some(tip_edges::TipRefine { faces: vec![face.clone(), face], ..req.clone() }), ..p.clone() }, b"x")
        );
        assert_eq!(prepare_hash(&p, b"x"), prepare_hash(&t, b"x"));
        // The script of the request is the script with the tip field; every key the module reads is in the parameters.
        assert_eq!(SCRIPT.matches(tip_edges::ANCHOR).count(), 1);
        let j = serde_json::to_value(&t).unwrap();
        let mut keys = 0;
        for line in tip_edges::SCRIPT.lines() {
            let mut rest = line;
            while let Some(i) = rest.find("p[\"") {
                rest = &rest[i + 3..];
                let key = &rest[..rest.find('"').unwrap()];
                assert!(j.get(key).is_some(), "tip_edges.py reads missing key {key}");
                keys += 1;
            }
        }
        assert!(keys >= 5, "{keys}");
        assert_eq!(j["tip_refine"]["size"], serde_json::json!(0.00014));
    }

    #[test]
    fn the_wake_box_extends_the_parameters_the_script_and_the_hash_only_when_asked_for() {
        let g = sample_geom();
        let atm = aero::atmosphere::AtmosphereModel::default().at(0.0);
        let o = CfdOptions { surface: SurfaceKind::Step, step_file: "r.step".into(), ..CfdOptions::rans() };
        let mut base = base_params(&o, &g, Path::new("/w/mesh"), 4, 1.0, "none");
        base.mode = "mesh".into();
        base.meshed = "half".into();
        let plain = mach_params(&base, Path::new("/w/mesh-M2"), &o, &g, &atm, 2.0, false);
        let boxed = mach_params(&base, Path::new("/w/mesh-M2"), &o, &g, &atm, 2.0, true);
        // Without the box: no key, and the hash is that of the scripts as they are (the formula of the mesh without the key).
        assert!(plain.wake.is_none() && !serde_json::to_string(&plain).unwrap().contains("\"wake\""));
        let mut q = plain.clone();
        for s in [&mut q.mode, &mut q.step_file, &mut q.prepared_brep, &mut q.tess_stl, &mut q.report_json, &mut q.out_su2, &mut q.stats_json] {
            s.clear();
        }
        q.threads = 0;
        let today = hash_parts(&[b"x", crate::case::hash_json(&keyed(&q)).as_bytes(), SCRIPT.as_bytes(), mesh::BL_LAYER.as_bytes(), mesh::WRITER.as_bytes()]);
        assert_eq!(step_mesh_hash(&plain, b"x"), today);
        // With the box: the box of the layer of the Mach number, its own hash; the rest of the parameters is the same.
        let w = boxed.wake.as_ref().unwrap();
        assert_eq!(w, &wake_box::request(&g, boxed.bl.as_ref().unwrap(), boxed.wall_size, boxed.growth));
        assert!((w.x0 - g.length).abs() < 1e-9 && (w.radius - 3.0 * g.ref_radius).abs() < 1e-9);
        assert_ne!(step_mesh_hash(&boxed, b"x"), today);
        assert_eq!(StepParams { wake: None, ..boxed.clone() }.bl, plain.bl);
        assert_eq!(step_mesh_hash(&StepParams { wake: None, ..boxed.clone() }, b"x"), today);
        assert_eq!(prepare_hash(&plain, b"x"), prepare_hash(&boxed, b"x"));
        // Another cap is another mesh; with the fin-tip refinement as well, the hash differs from both alone.
        let finer = StepParams { wake: Some(wake_box::WakeBox { cap: 0.5 * w.cap, ..w.clone() }), ..boxed.clone() };
        assert_ne!(step_mesh_hash(&finer, b"x"), step_mesh_hash(&boxed, b"x"));
        let face = tip_edges::TipFace { tag: 5, normal: [0.0, 1.0, 0.0], point: [1.4, 0.15, 0.0], bbox: [1.3, 0.15, -0.002, 1.5, 0.15, 0.002], width: 2e-3 };
        let req = tip_edges::request(vec![face], o.level_wall_size());
        let tips = StepParams { tip_refine: Some(req.clone()), ..plain.clone() };
        let both = StepParams { tip_refine: Some(req), ..boxed.clone() };
        let hs = [today.clone(), step_mesh_hash(&boxed, b"x"), step_mesh_hash(&tips, b"x"), step_mesh_hash(&both, b"x")];
        assert_eq!(hs.iter().collect::<std::collections::BTreeSet<_>>().len(), 4, "{hs:?}");
        // Euler: never a box.
        let euler = CfdOptions { surface: SurfaceKind::Step, step_file: "r.step".into(), base_treatment: Some(BaseTreatment::Flat), ..Default::default() };
        assert!(mach_params(&base, Path::new("/w/mesh"), &euler, &g, &atm, 2.0, true).wake.is_none());
    }

    #[test]
    fn only_rans_without_false_asks_for_the_tip_refinement() {
        let g = sample_geom();
        let f = g.fins.as_ref().unwrap();
        // A planar face at the tip radius of the sample's fins, facing radially outward, along the tip chord, 2.7 mm wide.
        let r_tip = f.body_radius + f.span;
        let tip = FaceInfo {
            tag: 21,
            kind: "BSpline surface".into(),
            area: 2.7e-4,
            centroid: [1.43, r_tip, 0.0],
            normal: [0.0, 1.0, 0.0],
            planar: true,
            width: 2.7e-3,
            bbox: [1.43 - 0.5 * f.tip_chord, r_tip, -0.002, 1.43 + 0.5 * f.tip_chord, r_tip, 0.002],
            base: false,
        };
        let step = |o: CfdOptions| CfdOptions { surface: SurfaceKind::Step, step_file: "r.step".into(), ..o };
        let rans = step(CfdOptions::rans());
        assert!(matches!(tip_selection(&rans, std::slice::from_ref(&tip), &g), Some(tip_edges::Selection::Faces(v)) if v.len() == 1 && v[0].tag == 21));
        assert!(matches!(
            tip_selection(&step(CfdOptions { tip_refinement: Some(true), ..CfdOptions::rans() }), std::slice::from_ref(&tip), &g),
            Some(tip_edges::Selection::Faces(_))
        ));
        // `false` and Euler: no request, so the parameters, the script and the hash stay those of a configuration without the key.
        assert_eq!(tip_selection(&step(CfdOptions { tip_refinement: Some(false), ..CfdOptions::rans() }), std::slice::from_ref(&tip), &g), None);
        assert_eq!(tip_selection(&step(CfdOptions { base_treatment: Some(BaseTreatment::Flat), ..Default::default() }), std::slice::from_ref(&tip), &g), None);
        // RANS on a shape without a tip face: asked for, nothing found.
        assert!(matches!(tip_selection(&rans, &[], &g), Some(tip_edges::Selection::NoTipFace(_))));
    }

    /// A mirror check that passed (`ok`) or failed.
    fn plane_check(name: &str, ok: bool) -> crate::symmetry::PlaneCheck {
        crate::symmetry::PlaneCheck {
            plane: name.into(),
            symmetric: ok,
            max_mismatch: if ok { 1e-9 } else { 0.007 },
            vertices: 10,
            vertices_matched: if ok { 10 } else { 6 },
            triangulation_identical: ok,
            tolerance: 1e-6,
            reason: (!ok).then(|| "feature not mirrored".to_string()),
        }
    }

    #[test]
    fn a_half_domain_that_cannot_be_cut_is_meshed_as_the_full_domain() {
        // A shape symmetric about y = 0 only: the half domain (pitch plane), then the fallback to the full domain.
        let opt = CfdOptions { surface: SurfaceKind::Step, step_file: "r.step".into(), alphas_deg: vec![0.0, 4.0], ..Default::default() };
        let mut d = crate::symmetry::decide(&opt, &plane_check("y", true), &plane_check("z", false)).unwrap();
        assert_eq!((d.chosen.as_str(), d.meshed.as_str()), ("pitch_plane", "half"));
        full_instead_of_half(&mut d);
        assert_eq!((d.chosen.as_str(), d.meshed.as_str()), ("pitch_plane", "full"));
        assert!(d.reason.contains("the half domain cannot be cut from the CAD shape"), "{}", d.reason);
        // The options to run with: the full SU2 domain, the shape symmetry of the verified surface, both signs of the angles.
        let ropt = crate::symmetry::apply(&opt, &d);
        assert!(!ropt.symmetry && !ropt.z_mirror_mesh);
        assert_eq!(ropt.shape(), crate::config::ShapeSymmetry::PitchPlane);
        let a: Vec<f64> = crate::case::case_list(&ropt).iter().map(|c| c.alpha_deg).collect();
        assert!(a.contains(&-4.0) && a.contains(&4.0) && a.contains(&0.0), "{a:?}");
        // After the quarter fallback the chain continues: quarter -> half -> full.
        let mut q = crate::symmetry::decide(&opt, &plane_check("y", true), &plane_check("z", true)).unwrap();
        assert_eq!(q.meshed, "quarter");
        half_instead_of_quarter(&mut q);
        assert_eq!(q.meshed, "half");
        full_instead_of_half(&mut q);
        assert_eq!((q.chosen.as_str(), q.meshed.as_str()), ("axisymmetric", "full"));
        assert!(q.reason.contains("quarter domain cannot be cut") && q.reason.contains("half domain cannot be cut"), "{}", q.reason);
        // The script names the marker where the cut of the half domain fails (volume count, no wall, no symmetry face) and not
        // for a shape without a base, which the full domain would not cure.
        assert!(SCRIPT.contains(&format!("HALF_FAILED = \"{HALF_FAILED}\"")));
        assert!(SCRIPT.matches("HALF_FAILED").count() >= 6, "{}", SCRIPT.matches("HALF_FAILED").count());
        assert!(SCRIPT.contains("(not wall or not symm)") && SCRIPT.contains("(not wall or not cut)"));
    }

    #[test]
    fn base_treatment_notes_of_step() {
        let s = CfdOptions { surface: SurfaceKind::Step, step_file: "r.step".into(), ..Default::default() };
        let (t, w) = base_treatment_notes(&CfdOptions { base_treatment: Some(BaseTreatment::Fairing), ..s.clone() });
        assert_eq!(t, "fairing");
        assert!(w[0].contains("CAD shape is MODIFIED"));
        assert_eq!(base_treatment_notes(&CfdOptions { model: FlowModel::Rans, ..s }).0, "none");
    }

    #[test]
    fn fin_refinement_is_euler_only_by_default_and_part_of_the_hash() {
        let p = params();
        let fr = p.fin_refine.clone().expect("Euler refines the fins by default");
        let g = sample_geom();
        let f = g.fins.as_ref().unwrap();
        assert!((fr.fin_size - f.thickness / 4.0).abs() < 1e-12 && fr.span == f.span && fr.profile.len() >= 2);
        let none = StepParams { fin_refine: None, ..p.clone() };
        assert_ne!(step_mesh_hash(&p, b"x"), step_mesh_hash(&none, b"x"));
        // The prepared shape does not depend on it.
        assert_eq!(prepare_hash(&p, b"x"), prepare_hash(&none, b"x"));
        // RANS (fin_size = wall_size) and an explicit fin_size = wall_size: no refinement, no key in params.json.
        assert!(fin_refine(&CfdOptions::rans(), &g).is_none());
        assert!(fin_refine(&CfdOptions { fin_size: crate::FinSize::Size(0.002), ..Default::default() }, &g).is_none());
        assert!(!serde_json::to_string(&none).unwrap().contains("fin_refine"));
        assert!(SCRIPT.contains("p.get(\"fin_refine\")") && SCRIPT.contains("    fin_field(surfaces)\n"));
    }
}
