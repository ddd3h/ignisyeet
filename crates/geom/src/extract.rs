// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Extraction of an axisymmetric body profile and a trapezoidal fin set from a rocket mesh.
//!
//! The mesh is sliced perpendicular to its principal (longest) axis. In each slice the body
//! radius is the median over angular bins of the outermost point, which ignores the thin
//! fins. Points well outside the body radius are clustered by angle to find the fins.
//!
//! # Implementation notes
//!
//! * **Axis.** The axis is the eigenvector of the largest eigenvalue of the area-weighted vertex
//!   covariance matrix (symmetric 3x3, cyclic Jacobi in [`crate::math::sym_eigen`]). Its sign is
//!   fixed afterwards by the nose-orientation rules (fin position first, end radii second).
//! * **Slicing.** There are `n_slices` planes at the mid-points of equal intervals along the axis.
//!   An edge crosses a plane when its two end points fall on different sides of "x >= plane"
//!   (a vertex lying exactly on a plane is thus counted once), so a triangle yields zero or one
//!   segment per plane. A triangle only visits the planes inside its own x range. The distance
//!   from the axis is convex along a segment, so its end points bound the outline.
//! * **Body radius.** The outermost radius per 5 degree bin (72 bins) is taken per slice and the
//!   slice radius is the median over the filled bins; fins fill only a few bins, interior parts
//!   are hidden behind the outer points of the same bin. A slice whose cut segments subtend less than
//!   three quarters of a circle in total has no body; only fin analysis uses its nearest body radius.
//! * **Fins.** Points beyond the body radius plus `fin_threshold * r_ref` are fin points. Per
//!   slice they are clustered by angle (gap above 10 degrees, wrapping at 360 degrees). The
//!   fin count is the most frequent cluster count; the fin run is the contiguous run of slices
//!   with fin points whose summed span is largest; the root is the range of slices with a segment
//!   crossing the body surface. Tip chord comes from the fin area (trapezoid of equal area),
//!   sweep from the first slice reaching 97 % of the span, thickness from the circumferential
//!   width of each cluster (median over slices and fins); the trailing-edge thickness from the
//!   width on the last root slice over the fin points above 20 % of the span (median over the fins). The
//!   leading and trailing edge are extrapolated linearly from the first two root slices (at most
//!   three slice intervals).
//! * **Orientation.** Fin root centre more than 0.08 L from the middle decides the aft end;
//!   otherwise the end with the smaller summed radius of its two end slices is the nose.

use crate::math::{sym_eigen, Vec3};
use crate::stl::Triangle;
use anyhow::{bail, Result};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::f64::consts::PI;

#[derive(Debug, Clone)]
pub struct ExtractOptions {
    pub n_slices: usize,
    /// Direction (in mesh coordinates) the nose points to. `None` = detect automatically.
    pub nose_direction: Option<Vec3>,
    /// A point counts as fin when it lies this fraction of the max body radius outside the body.
    pub fin_threshold: f64,
}

impl Default for ExtractOptions {
    fn default() -> Self {
        Self { n_slices: 600, nose_direction: None, fin_threshold: 0.05 }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ProfilePoint {
    /// Distance aft of the nose tip \[m\].
    pub x: f64,
    /// Body radius \[m\].
    pub r: f64,
    /// Fin tip radius minus body radius at this station (0 = no fin) \[m\].
    pub fin_span: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Nose {
    pub length: f64,
    pub base_radius: f64,
    /// Half angle of the profile at the nose/body joint \[deg\] (cone: atan(R/L), tangent ogive: ~0).
    pub joint_half_angle_deg: f64,
    /// Nose volume divided by the enclosing cylinder volume (cone 1/3, tangent ogive ~0.5+).
    pub volume_ratio: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Boattail {
    pub length: f64,
    pub r_fore: f64,
    pub r_aft: f64,
}

impl Boattail {
    /// Length over the diameter reduction, `L / (d_fore - d_aft)`.
    pub fn gamma(&self) -> f64 {
        self.length / (2.0 * (self.r_fore - self.r_aft)).max(1e-9)
    }

    /// An abrupt step rather than a tapered boattail (`gamma < 1`): its aft face is steeper than 26.6 deg.
    pub fn is_step(&self) -> bool {
        self.gamma() < 1.0
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FinSet {
    pub count: usize,
    pub root_chord: f64,
    pub tip_chord: f64,
    pub span: f64,
    /// Axial distance from root leading edge to tip leading edge.
    pub sweep: f64,
    /// Fin thickness \[m\]: the median over the slices and fins of the circumferential width of the fin. It is the
    /// thickness of the section as a whole (meshing, friction, the panel half-thickness), not of the trailing edge
    /// (see `te_thickness`): for a wedge it is about half the width at the trailing edge.
    pub thickness: f64,
    /// Circumferential width of the fin at its trailing edge \[m\]: the width of the aft-facing trailing-edge face
    /// of a blunt (square) edge, near zero for a pointed one. Measured on the last slice of the root chord, over the
    /// fin points above 20 % of the span (clear of the junction fillets), as the median over the fins. `None` when it
    /// was not measured (a `geometry.json` without the field, a fin set given without a geometry to extract it from):
    /// [`FinSet::trailing_edge_thickness`] then returns `thickness`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub te_thickness: Option<f64>,
    /// Root leading edge, distance aft of the nose tip.
    pub x_le_root: f64,
    /// Body radius at the fin root.
    pub body_radius: f64,
    /// Fin cant angle \[deg\]; positive cant produces a positive roll moment about the forward body x axis.
    #[serde(default)]
    pub cant_deg: f64,
}

impl FinSet {
    /// Width of the trailing-edge face \[m\]: `te_thickness` where it is known, otherwise `thickness` (a fin of
    /// constant thickness has the same width everywhere).
    pub fn trailing_edge_thickness(&self) -> f64 {
        self.te_thickness.unwrap_or(self.thickness)
    }
    /// Planform area of a single fin.
    pub fn area(&self) -> f64 {
        0.5 * (self.root_chord + self.tip_chord) * self.span
    }
    /// Mean aerodynamic chord length.
    pub fn mac(&self) -> f64 {
        let (a, b) = (self.root_chord, self.tip_chord);
        if a + b <= 0.0 {
            return 0.0;
        }
        2.0 / 3.0 * (a + b - a * b / (a + b))
    }
    /// Axial offset of the MAC leading edge from the root leading edge.
    pub fn mac_le_offset(&self) -> f64 {
        let (a, b) = (self.root_chord, self.tip_chord);
        if a + b <= 0.0 {
            return 0.0;
        }
        self.sweep * (a + 2.0 * b) / (3.0 * (a + b))
    }
    /// Sweep angle of the mid-chord line \[rad\].
    pub fn midchord_sweep(&self) -> f64 {
        ((self.sweep + 0.5 * self.tip_chord - 0.5 * self.root_chord) / self.span).atan()
    }
    /// Sweep angle of the leading edge \[rad\].
    pub fn le_sweep(&self) -> f64 {
        (self.sweep / self.span).atan()
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Frame {
    /// Mesh-coordinate point on the body axis used as origin of the radial coordinates.
    pub axis_point: [f64; 3],
    /// Unit vector (mesh coordinates) pointing from the nose towards the tail.
    pub aft_direction: [f64; 3],
    /// Nose tip position along the aft direction relative to `axis_point`.
    pub nose_offset: f64,
}

impl Frame {
    /// Body axes expressed in mesh (STL) coordinates: x forward (towards the nose), y and z across.
    ///
    /// y is `aft × helper` with helper the mesh x axis (or y when the body lies along x), and
    /// z completes the right-handed set. Every component that needs a body-fixed lateral direction
    /// (6-component coefficients, CG offsets, products of inertia, thrust misalignment) uses these axes.
    pub fn body_basis(&self) -> [Vec3; 3] {
        let aft = Vec3::new(self.aft_direction[0], self.aft_direction[1], self.aft_direction[2]).normalized();
        let helper = if aft.x.abs() < 0.9 { Vec3::new(1.0, 0.0, 0.0) } else { Vec3::new(0.0, 1.0, 0.0) };
        let ey = aft.cross(helper).normalized();
        let ez_aft = aft.cross(ey);
        [aft * -1.0, ey, ez_aft * -1.0]
    }
    /// Mesh point -> body coordinates with the origin at the nose tip (x forward, so x <= 0 on the body).
    pub fn to_body(&self, v: Vec3) -> Vec3 {
        let [ex, ey, ez] = self.body_basis();
        let d = v - Vec3::new(self.axis_point[0], self.axis_point[1], self.axis_point[2]);
        Vec3::new(d.dot(ex) + self.nose_offset, d.dot(ey), d.dot(ez))
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Geometry {
    pub length: f64,
    pub ref_radius: f64,
    pub ref_area: f64,
    pub base_radius: f64,
    pub nose: Nose,
    pub boattail: Option<Boattail>,
    pub wetted_area_body: f64,
    pub volume: f64,
    pub planform_area: f64,
    pub planform_centroid: f64,
    pub fins: Option<FinSet>,
    pub frame: Frame,
    pub profile: Vec<ProfilePoint>,
    /// Plausibility findings of the extraction (orientation, proportions, protrusions); empty when
    /// nothing is suspicious.
    #[serde(default)]
    pub warnings: Vec<String>,
}

struct Slice {
    x: f64,
    r_body: f64,
    has_body: bool,
    /// Segment endpoints in polar form (r, theta).
    segs: Vec<[(f64, f64); 2]>,
}

const N_BINS: usize = 72;

/// Edge topology of a triangle surface after welding vertices closer than 1e-7 of the bounding-box
/// diagonal. Collapsed triangles (two welded vertices) are skipped.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct SurfaceCheck {
    /// Distinct edges.
    pub edges: usize,
    /// Edges used by one triangle only (holes, open boundaries).
    pub open: usize,
    /// Edges shared by more than two triangles.
    pub non_manifold: usize,
    /// The widest hole: the connected group of open edges with the largest [`Hole::width`].
    pub widest_hole: Option<Hole>,
}

/// A connected group of open edges (the boundary of a hole), in mesh units.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Hole {
    /// Open edges bounding the hole.
    pub edges: usize,
    /// Size of the hole: the largest distance between its boundary vertices (estimate).
    pub extent: f64,
    /// Magnitude of the vector area enclosed by the boundary (the area of the missing surface for a
    /// consistently oriented mesh).
    pub area: f64,
}

impl Hole {
    /// Mean width of the hole, area / extent: small for a missing sliver triangle however long it is,
    /// about 0.39 diameters for a missing circular end cap.
    pub fn width(&self) -> f64 {
        if self.extent > 0.0 {
            self.area / self.extent
        } else {
            0.0
        }
    }
}

/// Fraction of open edges above which the surface counts as clearly not closed.
const MAX_OPEN_EDGE_FRACTION: f64 = 0.01;

/// Width of a hole, as a fraction of the body diameter, above which the surface counts as clearly
/// not closed (a missing end cap has 0.39, a missing fin side face several tenths).
const MAX_HOLE_WIDTH: f64 = 0.1;

pub fn surface_check(tris: &[Triangle]) -> SurfaceCheck {
    let (mut lo, mut hi) = (Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY), Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY));
    for v in tris.iter().flatten() {
        lo = Vec3::new(lo.x.min(v.x), lo.y.min(v.y), lo.z.min(v.z));
        hi = Vec3::new(hi.x.max(v.x), hi.y.max(v.y), hi.z.max(v.z));
    }
    let diag = (hi - lo).norm();
    if !(diag.is_finite() && diag > 0.0) {
        return SurfaceCheck::default();
    }
    let tol = 1e-7 * diag;
    let mut ids: HashMap<[i64; 3], usize> = HashMap::new();
    let mut pos: Vec<Vec3> = Vec::new();
    let mut id = |v: Vec3| {
        let k = [((v.x - lo.x) / tol).round() as i64, ((v.y - lo.y) / tol).round() as i64, ((v.z - lo.z) / tol).round() as i64];
        let n = ids.len();
        *ids.entry(k).or_insert_with(|| {
            pos.push(v);
            n
        })
    };
    // Undirected edge -> (use count, the edge as directed in its first triangle).
    let mut edges: HashMap<(usize, usize), (u32, (usize, usize))> = HashMap::new();
    for t in tris {
        let [a, b, c] = t.map(&mut id);
        if a == b || b == c || a == c {
            continue;
        }
        for (p, q) in [(a, b), (b, c), (c, a)] {
            edges.entry((p.min(q), p.max(q))).or_insert((0, (p, q))).0 += 1;
        }
    }
    let open: Vec<(usize, usize)> = edges.values().filter(|e| e.0 == 1).map(|e| e.1).collect();
    SurfaceCheck { edges: edges.len(), open: open.len(), non_manifold: edges.values().filter(|e| e.0 > 2).count(), widest_hole: widest_hole(&open, &pos) }
}

/// Groups the directed open edges into connected boundaries and returns the widest one.
fn widest_hole(open: &[(usize, usize)], pos: &[Vec3]) -> Option<Hole> {
    let mut parent: HashMap<usize, usize> = HashMap::new();
    fn find(parent: &mut HashMap<usize, usize>, v: usize) -> usize {
        let mut r = v;
        while let Some(&p) = parent.get(&r) {
            if p == r {
                break;
            }
            r = p;
        }
        parent.insert(v, r);
        r
    }
    for &(a, b) in open {
        parent.entry(a).or_insert(a);
        parent.entry(b).or_insert(b);
        let (ra, rb) = (find(&mut parent, a), find(&mut parent, b));
        if ra != rb {
            parent.insert(ra, rb);
        }
    }
    // Per boundary: edge count, vector area (sum of p x q / 2 over the directed edges), vertices.
    let mut groups: HashMap<usize, (usize, Vec3, Vec<Vec3>)> = HashMap::new();
    let origin = open.first().map_or(Vec3::ZERO, |e| pos[e.0]);
    for &(a, b) in open {
        let r = find(&mut parent, a);
        let g = groups.entry(r).or_insert((0, Vec3::ZERO, Vec::new()));
        let (p, q) = (pos[a] - origin, pos[b] - origin);
        g.0 += 1;
        g.1 += p.cross(q) * 0.5;
        g.2.push(p);
    }
    // The extent is the double-sweep estimate of the largest vertex distance (the farthest vertex from
    // the farthest vertex of an arbitrary one): exact for a circle, at least half the true value.
    let farthest = |from: Vec3, vs: &[Vec3]| vs.iter().copied().max_by(|a, b| (*a - from).norm().total_cmp(&(*b - from).norm())).unwrap_or(from);
    groups
        .into_values()
        .map(|(edges, area, vs)| {
            let a = farthest(vs[0], &vs);
            let b = farthest(a, &vs);
            Hole { edges, extent: (b - a).norm(), area: area.norm() }
        })
        .max_by(|a, b| a.width().total_cmp(&b.width()))
}

/// An error for a clearly open surface (more than 1 % of the edges open), a warning for a few open or
/// non-manifold edges.
fn surface_findings(c: &SurfaceCheck) -> Result<Option<String>> {
    if c.open as f64 > MAX_OPEN_EDGE_FRACTION * c.edges as f64 {
        bail!(
            "[IY-G010] the STL surface is not closed: {} open edges of {} ({:.1} %): {CLOSED_SURFACE_HINT}",
            c.open,
            c.edges,
            100.0 * c.open as f64 / c.edges.max(1) as f64
        );
    }
    let mut parts = Vec::new();
    if c.open > 0 {
        parts.push(format!("{} open", c.open));
    }
    if c.non_manifold > 0 {
        parts.push(format!("{} non-manifold (shared by more than two triangles)", c.non_manifold));
    }
    Ok((!parts.is_empty())
        .then(|| format!("[IY-G501] the STL surface has {} edges of {}: small mesh defects, check the extracted geometry", parts.join(" and "), c.edges)))
}

const CLOSED_SURFACE_HINT: &str =
    "the geometry extraction needs a closed (watertight) surface; repair the mesh (close the holes) or export the rocket as a solid";

/// An error when the widest hole of the surface is wider than [`MAX_HOLE_WIDTH`] body diameters
/// (`diameter` in mesh units): a missing end cap, fin face or part of the body, which the edge
/// fraction alone does not catch on a finely meshed surface.
fn hole_finding(c: &SurfaceCheck, diameter: f64) -> Result<()> {
    if let Some(h) = c.widest_hole {
        if h.width() > MAX_HOLE_WIDTH * diameter {
            bail!(
                "[IY-G011] the STL surface is not closed: a hole bounded by {} open edges is {:.3} m across ({:.0} % of the body diameter {diameter:.3} m): {CLOSED_SURFACE_HINT}",
                h.edges,
                h.extent,
                100.0 * h.extent / diameter
            );
        }
    }
    Ok(())
}

pub fn extract(tris: &[Triangle], opt: &ExtractOptions) -> Result<Geometry> {
    if opt.n_slices < 20 {
        bail!("[IY-G012] n_slices must be at least 20");
    }
    // Area-weighted centroid and covariance of triangle centroids.
    let mut area = 0.0;
    let mut c = Vec3::ZERO;
    for t in tris {
        let a = 0.5 * (t[1] - t[0]).cross(t[2] - t[0]).norm();
        area += a;
        c += (t[0] + t[1] + t[2]) / 3.0 * a;
    }
    if area <= 0.0 {
        bail!("[IY-G013] mesh has zero surface area");
    }
    let surface = surface_check(tris);
    let surface_note = surface_findings(&surface)?;
    c = c / area;
    let mut cov = [[0.0; 3]; 3];
    for t in tris {
        let a = 0.5 * (t[1] - t[0]).cross(t[2] - t[0]).norm();
        for v in t {
            let d = *v - c;
            for i in 0..3 {
                for j in 0..3 {
                    cov[i][j] += a * d[i] * d[j];
                }
            }
        }
    }
    let ex = match opt.nose_direction {
        Some(d) => -d.normalized(),
        None => sym_eigen(cov).1[0],
    };
    let helper = if ex.x.abs() < 0.9 { Vec3::new(1.0, 0.0, 0.0) } else { Vec3::new(0.0, 1.0, 0.0) };
    let ey = ex.cross(helper).normalized();
    let ez = ex.cross(ey);
    let local: Vec<[Vec3; 3]> = tris
        .iter()
        .map(|t| {
            t.map(|v| {
                let d = v - c;
                Vec3::new(d.dot(ex), d.dot(ey), d.dot(ez))
            })
        })
        .collect();
    let (mut xmin, mut xmax) = (f64::INFINITY, f64::NEG_INFINITY);
    for t in &local {
        for v in t {
            xmin = xmin.min(v.x);
            xmax = xmax.max(v.x);
        }
    }
    let length = xmax - xmin;
    if length <= 0.0 {
        bail!("[IY-G014] degenerate mesh");
    }

    let mut slices = slice_mesh(&local, xmin, length, opt.n_slices);
    let n = slices.len();
    let dx = length / n as f64;
    let (r_max, r_note) = reference_radius(&slices);
    if r_max <= 0.0 {
        bail!("[IY-G015] could not determine body radius");
    }
    hole_finding(&surface, 2.0 * r_max)?;
    let mut warnings: Vec<String> = Vec::new();
    warnings.extend(surface_note);
    warnings.extend(r_note);

    // Orientation. The fin set is the most reliable cue (fins sit in the aft part of the body);
    // the radius at the extreme ends (a pointed or rounded nose tip is smaller than the base end,
    // also with a boattail or a protruding nozzle) is the fallback.
    let fin_thr = opt.fin_threshold * r_max;
    let fins_fwd = {
        let info: Vec<FinSlice> = slices.iter().map(|s| fin_slice(s, fin_thr)).collect();
        detect_fins(&slices, &info, dx)
    };
    let fin_pos = fins_fwd.as_ref().map(|f| (f.x_le_root + 0.5 * f.root_chord) / length);
    let front_tip: f64 = slices.iter().take(2).map(|s| s.r_body).sum();
    let back_tip: f64 = slices.iter().rev().take(2).map(|s| s.r_body).sum();
    let shape_flip = front_tip > back_tip;
    let flip = match (opt.nose_direction, fin_pos) {
        (Some(_), _) => false,
        (None, Some(p)) if (p - 0.5).abs() > 0.08 => {
            let by_fins = p < 0.5;
            if by_fins != shape_flip {
                warnings.push(
                    "[IY-G503] the nose/tail shape and the fin position suggest opposite orientations; the fin position was used (set nose_direction to override)".into(),
                );
            }
            by_fins
        }
        (None, _) => {
            warnings
                .push("[IY-G504] orientation decided from the end radii only (no clear fin set); check the extracted nose/tail or set nose_direction".into());
            shape_flip
        }
    };
    let (aft, nose_offset) = if flip {
        slices.reverse();
        for s in &mut slices {
            s.x = length - s.x;
        }
        (-ex, -xmax)
    } else {
        (ex, xmin)
    };

    let fin_info: Vec<FinSlice> = slices.iter().map(|s| fin_slice(s, fin_thr)).collect();
    let fins = detect_fins(&slices, &fin_info, dx);
    let profile = slices.iter().zip(&fin_info).filter(|(s, _)| s.has_body).map(|(s, f)| ProfilePoint { x: s.x, r: s.r_body, fin_span: f.span }).collect();
    let body: Vec<&Slice> = slices.iter().filter(|s| s.has_body).collect();
    let length = if body.len() == n { length } else { body.last().unwrap().x - body[0].x + dx };
    let slices = body;
    let n = slices.len();

    // Nose.
    let i_nose = nose_end(&slices, r_max);
    let nose_len = slices[i_nose].x;
    let nose_r = slices[i_nose].r_body;
    let k0 = ((i_nose as f64) * 0.9) as usize;
    let joint = if i_nose > k0 + 1 { ((slices[i_nose].r_body - slices[k0].r_body) / (slices[i_nose].x - slices[k0].x)).atan() } else { 0.0 };
    let nose_vol: f64 = slices[..=i_nose].iter().map(|s| PI * s.r_body * s.r_body * dx).sum();
    let volume_ratio = if nose_len > 0.0 { nose_vol / (PI * nose_r * nose_r * nose_len) } else { 0.0 };

    // Boattail.
    let base_radius = slices[n - 1].r_body;
    let i_aft = slices.iter().rposition(|s| s.r_body >= 0.99 * r_max).unwrap_or(n - 1);
    let boattail = if n - 1 - i_aft > 2 && base_radius < 0.97 * r_max {
        Some(Boattail { length: length - slices[i_aft].x, r_fore: slices[i_aft].r_body, r_aft: base_radius })
    } else {
        None
    };

    // Integral properties of the body of revolution.
    let mut wet = 0.0;
    let mut vol = 0.0;
    let mut plan = 0.0;
    let mut plan_x = 0.0;
    for i in 0..n {
        let r = slices[i].r_body;
        let drdx = if i + 1 < n { (slices[i + 1].r_body - r) / dx } else { 0.0 };
        wet += 2.0 * PI * r * dx * (1.0 + drdx * drdx).sqrt();
        vol += PI * r * r * dx;
        plan += 2.0 * r * dx;
        plan_x += 2.0 * r * dx * slices[i].x;
    }

    // Plausibility checks.
    let d = 2.0 * r_max;
    if length / d < 3.0 || length / d > 40.0 {
        warnings.push(format!(
            "[IY-G505] length/diameter ratio {:.1} is unusual for a rocket (length {length:.3} m, diameter {d:.3} m); check the STL scale and units",
            length / d
        ));
    }
    if nose_len < 0.4 * d || nose_len > 8.0 * d {
        warnings.push(format!("[IY-G506] detected nose length {nose_len:.3} m ({:.1} calibers) is implausible", nose_len / d));
    }
    if base_radius > 1.05 * r_max {
        warnings.push(format!(
            "[IY-G507] the aft end of the mesh is wider than the body (radius {base_radius:.4} m vs {r_max:.4} m): a collar or ring may extend behind the body; \
             base drag uses this radius (check the aft body profile)"
        ));
    }
    if base_radius < 0.6 * r_max {
        warnings.push(format!(
            "[IY-G508] the base radius is only {:.0} % of the body radius (protruding nozzle or strong boattail); base drag uses this radius",
            100.0 * base_radius / r_max
        ));
    }
    if let Some(f) = &fins {
        let xc = (f.x_le_root + 0.5 * f.root_chord) / length;
        if f.x_le_root < 0.5 * length {
            warnings.push(format!(
                "[IY-G509] the fin root leading edge is at {:.0} % of the length, in the forward half; the body may be reversed (nose_direction)",
                100.0 * f.x_le_root / length
            ));
        } else if xc < 0.6 {
            warnings.push(format!("[IY-G510] the fins are centred at {:.0} % of the length, unusually far forward", 100.0 * xc));
        }
        if f.span > 2.0 * d {
            warnings.push(format!("[IY-G511] the fin span {:.3} m exceeds two body diameters ({d:.3} m)", f.span));
        }
    }

    Ok(Geometry {
        length,
        ref_radius: r_max,
        ref_area: PI * r_max * r_max,
        base_radius,
        nose: Nose { length: nose_len, base_radius: nose_r, joint_half_angle_deg: joint.to_degrees(), volume_ratio },
        boattail,
        wetted_area_body: wet,
        volume: vol,
        planform_area: plan,
        planform_centroid: if plan > 0.0 { plan_x / plan } else { 0.0 },
        fins,
        frame: Frame { axis_point: [c.x, c.y, c.z], aft_direction: [aft.x, aft.y, aft.z], nose_offset },
        profile,
        warnings,
    })
}

/// A warning when a fin trailing edge (root or tip) lies aft of the body end `length` (both measured
/// aft of the nose tip): Barrowman's fin-body interference assumes that the body continues behind the
/// fin root chord.
pub fn fin_overhang_warning(f: &FinSet, length: f64) -> Option<String> {
    let te = (f.x_le_root + f.root_chord).max(f.x_le_root + f.sweep + f.tip_chord);
    (f.count > 0 && f.span > 0.0 && te > length + 1e-3 * length.max(1.0)).then(|| {
        format!(
            "[IY-G512] the fin trailing edge at {te:.4} m lies aft of the body end at {length:.4} m: Barrowman's fin-body interference assumes that the body continues behind the fin root chord"
        )
    })
}

/// Reference (maximum body) radius that ignores short protrusions: the largest per-slice radius,
/// unless it exceeds the 90th percentile by more than 15 %, which only a short ring or collar
/// does (a cone-only or boattailed body stays below that ratio); then the percentile is used.
fn reference_radius(slices: &[Slice]) -> (f64, Option<String>) {
    let max = slices.iter().filter(|s| s.has_body).map(|s| s.r_body).fold(0.0, f64::max);
    let mut v: Vec<f64> = slices.iter().filter(|s| s.has_body).map(|s| s.r_body).filter(|&r| r > 0.0).collect();
    if v.is_empty() {
        return (0.0, None);
    }
    v.sort_by(|a, b| a.total_cmp(b));
    let p90 = v[((v.len() - 1) as f64 * 0.9) as usize];
    if max <= 1.15 * p90 {
        (max, None)
    } else {
        (p90, Some(format!("[IY-G502] a short feature with radius {max:.4} m exceeds the typical body radius {p90:.4} m and was ignored")))
    }
}

/// Index of the slice where the nose ends: the first with a radius within 0.1 % of the radius of the body tube. The tube
/// radius is the median over the slices of at least 98 % of the largest radius, so that a section a little wider than the
/// tube (a fin can, a coupler) does not move the end of a tangent ogive, which approaches the tube radius with zero slope.
fn nose_end(slices: &[&Slice], r_max: f64) -> usize {
    let mut v: Vec<f64> = slices.iter().map(|s| s.r_body).filter(|&r| r >= 0.98 * r_max).collect();
    v.sort_by(|a, b| a.total_cmp(b));
    let tube = v.get(v.len() / 2).copied().unwrap_or(r_max);
    slices.iter().position(|s| s.r_body >= 0.999 * tube).unwrap_or(0)
}

/// Cuts the mesh (in the axis frame, `xmin` the nose-side end) with `n` planes at the mid-points of
/// equal intervals and returns, per plane, the cut segments as `(radius, angle)` end points and the
/// body radius (median over the filled 5 degree bins of the per-bin maximum radius).
fn slice_mesh(local: &[[Vec3; 3]], xmin: f64, length: f64, n: usize) -> Vec<Slice> {
    let dx = length / n as f64;
    let mut slices: Vec<Slice> = (0..n).map(|i| Slice { x: (i as f64 + 0.5) * dx, r_body: 0.0, has_body: false, segs: Vec::new() }).collect();
    for t in local {
        let xs = t.map(|v| v.x - xmin);
        let lo = xs.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = xs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let i0 = ((lo / dx - 0.5).ceil().max(0.0)) as usize;
        let i1 = (((hi / dx - 0.5).floor()) as isize).min(n as isize - 1);
        if i1 < i0 as isize {
            continue;
        }
        for (i, slice) in slices.iter_mut().enumerate().take(i1 as usize + 1).skip(i0) {
            let xs_i = (i as f64 + 0.5) * dx;
            let mut pts = [(0.0, 0.0); 2];
            let mut k = 0;
            for e in 0..3 {
                let (a, b) = (e, (e + 1) % 3);
                let (above_a, above_b) = (xs[a] >= xs_i, xs[b] >= xs_i);
                if above_a != above_b && k < 2 {
                    let s = (xs_i - xs[a]) / (xs[b] - xs[a]);
                    let p = t[a] + (t[b] - t[a]) * s;
                    pts[k] = (p.y.hypot(p.z), p.z.atan2(p.y));
                    k += 1;
                }
            }
            if k == 2 {
                slice.segs.push(pts);
            }
        }
    }
    for s in &mut slices {
        s.has_body = encircles_axis(&s.segs);
        let mut bins = [0.0f64; N_BINS];
        for seg in &s.segs {
            for &(r, th) in seg {
                let b = (((th + PI) / (2.0 * PI) * N_BINS as f64) as usize).min(N_BINS - 1);
                bins[b] = bins[b].max(r);
            }
        }
        let mut filled: Vec<f64> = bins.iter().copied().filter(|&r| r > 0.0).collect();
        s.r_body = if filled.len() >= 3 {
            filled.sort_by(|a, b| a.total_cmp(b));
            filled[filled.len() / 2]
        } else {
            filled.iter().copied().fold(0.0, f64::max)
        };
    }
    // Fins beyond either body end still need a body surface for their span and root chord.
    let body: Vec<(usize, f64)> = slices.iter().enumerate().filter(|(_, s)| s.has_body).map(|(i, s)| (i, s.r_body)).collect();
    for (i, s) in slices.iter_mut().enumerate().filter(|(_, s)| !s.has_body) {
        s.r_body = body.iter().min_by_key(|(j, _)| i.abs_diff(*j)).map_or(0.0, |(_, r)| *r);
    }
    slices
}

/// Whether the cut segments of one slice go around the axis (a body is cut) and not only through a few fins: the angles
/// the segments subtend, added up, are at least three quarters of a circle. A coarse polygon (the tessellated apex of the
/// nose) subtends the full circle however few its vertices are; the fins subtend a few degrees each.
fn encircles_axis(segs: &[[(f64, f64); 2]]) -> bool {
    let covered: f64 = segs
        .iter()
        .map(|seg| {
            let d = (seg[1].1 - seg[0].1).abs();
            d.min(2.0 * PI - d)
        })
        .sum();
    covered >= 1.5 * PI
}

#[derive(Debug, Clone, Default)]
struct FinSlice {
    clusters: Vec<Vec<(f64, f64)>>,
    span: f64,
    strip: f64,
    attached: bool,
}

/// Fin points of one slice: end points farther than the body radius plus `thr`, clustered by angle
/// (gap above 10 degrees; the first and last cluster merge across 0/360 degrees). `attached` is set
/// when a segment crosses the body surface (the fin root), `span` is the largest fin height and `strip` the radial extent of
/// the fin points (the part of the fin behind the root chord does not reach the body surface).
fn fin_slice(s: &Slice, thr: f64) -> FinSlice {
    let limit = s.r_body + thr;
    let mut out: Vec<(f64, f64)> = Vec::new();
    let mut attached = false;
    for seg in &s.segs {
        let (o0, o1) = (seg[0].0 > limit, seg[1].0 > limit);
        if o0 != o1 {
            attached = true;
        }
        for (&p, o) in seg.iter().zip([o0, o1]) {
            if o {
                out.push(p);
            }
        }
    }
    if out.is_empty() {
        return FinSlice::default();
    }
    out.sort_by(|a, b| a.1.total_cmp(&b.1));
    let gap = 10f64.to_radians();
    let mut clusters: Vec<Vec<(f64, f64)>> = vec![vec![out[0]]];
    for w in out.windows(2) {
        if w[1].1 - w[0].1 > gap {
            clusters.push(Vec::new());
        }
        clusters.last_mut().unwrap().push(w[1]);
    }
    if clusters.len() > 1 {
        let first = clusters[0][0].1;
        let last = clusters.last().unwrap().last().unwrap().1;
        if first + 2.0 * PI - last <= gap {
            let tail = clusters.pop().unwrap();
            clusters[0].extend(tail);
        }
    }
    let r_out = out.iter().map(|p| p.0).fold(0.0, f64::max);
    let r_in = out.iter().map(|p| p.0).fold(f64::INFINITY, f64::min);
    FinSlice { clusters, span: r_out - s.r_body, strip: r_out - r_in, attached }
}

/// Builds the trapezoidal fin set from the per-slice fin points: picks the contiguous run of fin
/// slices with the largest summed span (so a canard does not win over the main fins), takes the
/// most frequent cluster count as the fin count and derives root chord, tip chord (equal-area
/// trapezoid), span, sweep and thickness. Returns `None` when the run is shorter than three slices.
fn detect_fins(slices: &[Slice], info: &[FinSlice], dx: f64) -> Option<FinSet> {
    // Largest contiguous run of slices containing fin points (weighted by span).
    let mut best: Option<(usize, usize, f64)> = None;
    let mut i = 0;
    while i < info.len() {
        if info[i].clusters.is_empty() {
            i += 1;
            continue;
        }
        let start = i;
        let mut w = 0.0;
        while i < info.len() && !info[i].clusters.is_empty() {
            w += info[i].span;
            i += 1;
        }
        if best.is_none_or(|b| w > b.2) {
            best = Some((start, i - 1, w));
        }
    }
    let (g0, g1, _) = best?;
    if g1 - g0 < 2 {
        return None;
    }
    let group = g0..=g1;

    let mut counts = std::collections::HashMap::new();
    for k in group.clone() {
        *counts.entry(info[k].clusters.len()).or_insert(0usize) += 1;
    }
    let count = counts.into_iter().max_by_key(|&(c, n)| (n, c)).map(|(c, _)| c)?;

    let root: Vec<usize> = group.clone().filter(|&k| info[k].attached).collect();
    let (r0, r1) = (*root.first()?, *root.last()?);
    // Fin points are only visible beyond the threshold radius, so where the span rises from
    // zero along the edge (swept or rounded edge: the end slice holds less than half the span)
    // extrapolate the span profile linearly to zero at both ends of the root to locate the
    // edges. An edge normal to the axis (unswept leading edge, trailing edge flush with the base)
    // reaches the full span within one slice; there the span difference of the two end slices is
    // noise, and the edge is the outer boundary of the end slice.
    let span_max = group.clone().map(|k| info[k].span).fold(0.0, f64::max);
    let edge = |k: usize, k2: usize, dir: f64| {
        let (s1, s2) = (info[k].span, info[k2].span);
        let half = slices[k].x + dir * 0.5 * dx;
        if k2 != k && s2 > s1 && s1 < 0.5 * span_max {
            let x0 = slices[k].x + dir * s1 * dx / (s2 - s1);
            if dir < 0.0 {
                x0.max(slices[k].x - 3.0 * dx).min(half)
            } else {
                x0.min(slices[k].x + 3.0 * dx).max(half)
            }
        } else {
            half
        }
    };
    let x_le_root = edge(r0, (r0 + 1).min(r1), -1.0);
    let x_te_root = edge(r1, r1.saturating_sub(1).max(r0), 1.0);
    let root_chord = x_te_root - x_le_root;
    let span = span_max;
    let fin_area: f64 = group.clone().map(|k| if k > r1 { info[k].strip } else { info[k].span } * dx).sum();
    let tip_chord = (2.0 * fin_area / span - root_chord).clamp(0.0, 3.0 * root_chord);
    let k_tip = group.clone().find(|&k| info[k].span >= 0.97 * span)?;
    let sweep = (slices[k_tip].x - 0.5 * dx - x_le_root) / 0.97;

    let mut body_r: Vec<f64> = root.iter().map(|&k| slices[k].r_body).collect();
    body_r.sort_by(|a, b| a.total_cmp(b));
    let body_radius = body_r[body_r.len() / 2];

    let mut th: Vec<f64> = Vec::new();
    for k in group {
        th.extend(cluster_widths(&slices[k], &info[k], 0.0, 0.9 * span));
    }
    let thickness = median(&mut th).unwrap_or(0.0);

    // The trailing-edge face: the width on the last slice of the root chord (or the nearest slice before it that has
    // measurable fin points), over the points above 20 % of the span. The lower limit keeps the junction fillets of a
    // CAD fin out of the width; there is no upper limit, because the cut of a flat face has its points at the edges of
    // its triangles and the outer edge of the fin is the one that always lies in the band.
    let te_thickness = (r0..=r1).rev().find_map(|k| median(&mut cluster_widths(&slices[k], &info[k], 0.2 * span, f64::INFINITY)));

    Some(FinSet { count, root_chord, tip_chord, span, sweep, thickness, te_thickness, x_le_root, body_radius, cant_deg: 0.0 })
}

/// Circumferential width of each fin cluster of a slice \[m\], measured over the points between `lo` and `hi` above
/// the body surface: the extent, across the mid-plane of the cluster, of `r sin(angle - mid angle)`. A cluster with
/// fewer than two points in the band gives no width.
fn cluster_widths(s: &Slice, f: &FinSlice, lo: f64, hi: f64) -> Vec<f64> {
    let (r_lo, r_hi) = (s.r_body + lo, s.r_body + hi);
    let mut out = Vec::new();
    for cl in &f.clusters {
        let (sx, sy) = cl.iter().fold((0.0, 0.0), |acc, p| (acc.0 + p.1.cos(), acc.1 + p.1.sin()));
        let phi = sy.atan2(sx);
        let d: Vec<f64> = cl.iter().filter(|p| p.0 >= r_lo && p.0 < r_hi).map(|p| p.0 * (p.1 - phi).sin()).collect();
        if d.len() >= 2 {
            let (min, max) = (d.iter().copied().fold(f64::INFINITY, f64::min), d.iter().copied().fold(f64::NEG_INFINITY, f64::max));
            out.push(max - min);
        }
    }
    out
}

/// Median (the upper middle element of an even count) of `v`, which is sorted by the call; `None` when empty.
fn median(v: &mut [f64]) -> Option<f64> {
    v.sort_by(|a, b| a.total_cmp(b));
    v.get(v.len() / 2).copied()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::Quat;
    use crate::sample::{NoseShape, SampleRocket};

    fn close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol
    }

    #[test]
    fn a_coarse_polygon_is_a_body_and_a_few_fins_are_not() {
        // Cut segments of a ring of `n` vertices at unequal angles, the widest step 63 degrees (the tessellated apex of a nose).
        let ring = |angles: &[f64], r: f64| -> Vec<[(f64, f64); 2]> {
            (0..angles.len()).map(|i| [(r, angles[i].to_radians() - PI), (r, angles[(i + 1) % angles.len()].to_radians() - PI)]).collect()
        };
        assert!(encircles_axis(&ring(&[0.0, 63.0, 100.0, 150.0, 200.0, 265.0, 300.0], 0.0004)));
        assert!(encircles_axis(&ring(&[0.0, 60.0, 120.0, 180.0, 240.0, 300.0], 0.05)));
        // Four fins: each a thin section of a few degrees at radii from the root to the tip.
        let fins: Vec<[(f64, f64); 2]> = (0..4)
            .flat_map(|k| {
                let c = (90.0 * f64::from(k)).to_radians() - PI;
                [[(0.07, c), (0.16, c)], [(0.16, c), (0.16, c + 0.02)], [(0.16, c + 0.02), (0.07, c + 0.02)]]
            })
            .collect();
        assert!(!encircles_axis(&fins));
        assert!(!encircles_axis(&[]));
    }

    /// A body profile as slices: a tangent ogive of length `nose` and radius `r`, the tube, and a section of radius `r_aft`
    /// over the last fifth of the length.
    fn ogive_tube_profile(n: usize, nose: f64, r: f64, r_aft: f64) -> Vec<Slice> {
        let rho = (r * r + nose * nose) / (2.0 * r);
        (0..n)
            .map(|i| {
                let x = (i as f64 + 0.5) / n as f64;
                let rad = if x < nose {
                    (rho * rho - (nose - x).powi(2)).sqrt() + r - rho
                } else if x < 0.8 {
                    r
                } else {
                    r_aft
                };
                Slice { x, r_body: rad, has_body: true, segs: Vec::new() }
            })
            .collect()
    }

    #[test]
    fn a_section_a_little_wider_than_the_tube_does_not_move_the_end_of_the_nose() {
        // Tube 141.0 mm, fin can 141.17 mm (0.12 % wider): the 99.9 % of the largest radius lies above the tube radius.
        let slices = ogive_tube_profile(600, 0.12, 0.0705, 0.07058);
        let r_max = 0.07058;
        assert!(slices.iter().all(|s| s.r_body < 0.999 * r_max || s.x >= 0.8), "the tube must lie below 99.9 % of the largest radius");
        let refs: Vec<&Slice> = slices.iter().collect();
        let i = nose_end(&refs, r_max);
        assert!(slices[i].x > 0.11 && slices[i].x < 0.12, "nose ends at {}", slices[i].x);
        // Without the wider section the end is the same.
        let plain = ogive_tube_profile(600, 0.12, 0.0705, 0.0705);
        let refs: Vec<&Slice> = plain.iter().collect();
        assert_eq!(nose_end(&refs, 0.0705), i);
    }

    #[test]
    fn open_surfaces_are_rejected_and_small_defects_warned() {
        let mesh = SampleRocket::default().mesh();
        let c = surface_check(&mesh);
        assert!(c.edges > 1000 && c.open == 0 && c.non_manifold == 0, "{c:?}");
        assert!(extract(&mesh, &ExtractOptions::default()).unwrap().warnings.is_empty());
        // One triangle: every edge is open.
        let one = vec![[Vec3::ZERO, Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)]];
        let c = surface_check(&one);
        assert_eq!((c.edges, c.open, c.non_manifold, c.widest_hole.map(|h| h.edges)), (3, 3, 0, Some(3)));
        assert!(close(c.widest_hole.unwrap().area, 0.5, 1e-12));
        let e = extract(&one, &ExtractOptions::default()).unwrap_err().to_string();
        assert_eq!(
            e,
            "[IY-G010] the STL surface is not closed: 3 open edges of 3 (100.0 %): the geometry extraction needs a closed (watertight) surface; repair the mesh (close the holes) or export the rocket as a solid"
        );
        // One missing triangle: a warning only.
        let holed = &mesh[1..];
        let c = surface_check(holed);
        assert_eq!((c.open, c.non_manifold), (3, 0));
        let g = extract(holed, &ExtractOptions::default()).unwrap();
        assert!(g.warnings.iter().any(|w| w.starts_with("[IY-G501] the STL surface has 3 open edges of")), "{:?}", g.warnings);
        // A missing end cap or half of the rocket is a hole about as wide as the body: an error even
        // though fewer than 1 % of the edges are open.
        let half = &mesh[..mesh.len() / 2];
        let c = surface_check(half);
        assert!((c.open as f64) < 0.01 * c.edges as f64, "{c:?}");
        let e = extract(half, &ExtractOptions::default()).unwrap_err().to_string();
        assert!(e.starts_with("[IY-G011] the STL surface is not closed: a hole bounded by ") && e.contains("% of the body diameter "), "{e}");
        let rk = SampleRocket { fin_count: 0, ..Default::default() };
        let full = rk.mesh();
        let no_base: Vec<Triangle> = full.iter().filter(|t| !t.iter().all(|v| close(v.x, rk.length, 1e-12))).copied().collect();
        assert_eq!(full.len() - no_base.len(), rk.segments);
        let e = extract(&no_base, &ExtractOptions::default()).unwrap_err().to_string();
        assert!(e.contains(&format!("a hole bounded by {} open edges is 0.100 m across (100 % of the body diameter 0.100 m)", rk.segments)), "{e}");
        // A missing flat side of a fin (the last fin box: 2 + 2 side triangles, then 8 edge triangles).
        let n = mesh.len();
        let fins_open: Vec<Triangle> = mesh[..n - 12].iter().chain(&mesh[n - 10..]).copied().collect();
        assert!(extract(&fins_open, &ExtractOptions::default()).unwrap_err().to_string().contains("not closed"));
        // A duplicated triangle makes its edges non-manifold.
        let mut dup = mesh.clone();
        dup.push(mesh[100]);
        assert_eq!(surface_check(&dup).non_manifold, 3);
        assert!(surface_findings(&surface_check(&dup)).unwrap().unwrap().contains("3 non-manifold"));
    }

    #[test]
    fn fins_behind_the_body_base_warn() {
        let g = extract(&SampleRocket::default().mesh(), &ExtractOptions::default()).unwrap();
        let f = g.fins.clone().unwrap();
        assert!(fin_overhang_warning(&f, g.length).is_none());
        let back = FinSet { x_le_root: g.length - 0.1, ..f.clone() };
        let w = fin_overhang_warning(&back, g.length).unwrap();
        assert!(w.starts_with("[IY-G512] the fin trailing edge at 1.59") && w.contains("lies aft of the body end at 1.5000 m"), "{w}");
        // swept tip behind the base, root ending at it
        let swept = FinSet { x_le_root: g.length - f.root_chord, sweep: f.root_chord, ..f };
        assert!(fin_overhang_warning(&swept, g.length).is_some());
    }

    #[test]
    fn overhanging_fins_keep_the_body_end_and_fin_dimensions() {
        for count in [4, 3, 2] {
            for offset in [0.0, 0.02] {
                let rk = SampleRocket {
                    length: 1.614,
                    radius: 0.055,
                    root_chord: 0.120,
                    tip_chord: 0.110,
                    sweep: 0.030,
                    span: 0.053,
                    thickness: 0.002,
                    fin_count: count,
                    fin_offset_from_base: offset,
                    ..Default::default()
                };
                for direction in [-1.0, 1.0] {
                    let mesh: Vec<Triangle> = rk.mesh().iter().map(|t| t.map(|v| Vec3::new(v.y, direction * v.z, direction * v.x))).collect();
                    let g = extract(&mesh, &ExtractOptions::default()).unwrap();
                    let dx = (rk.length + 0.02 - offset) / 600.0;
                    assert!(close(g.length, rk.length, dx), "length {}", g.length);
                    assert!(close(g.base_radius, rk.radius, 0.0001), "base {}", g.base_radius);
                    assert!(g.profile.last().unwrap().x <= rk.length);
                    assert!(g.warnings.iter().all(|w| !w.contains("IY-G502") && !w.contains("IY-G507")), "{:?}", g.warnings);
                    let f = g.fins.as_ref().unwrap();
                    assert_eq!(f.count, count);
                    assert!(close(f.span, rk.span, 0.002), "span {}", f.span);
                    assert!(close(f.root_chord, rk.root_chord, 0.006), "root {}", f.root_chord);
                    assert!(close(f.tip_chord, rk.tip_chord, 0.008), "tip {}", f.tip_chord);
                    assert!(close(f.sweep, rk.sweep, 0.008), "sweep {}", f.sweep);
                    assert!(close(f.thickness, rk.thickness, 0.0008), "thickness {}", f.thickness);
                    assert!(close(f.x_le_root, rk.length - offset - rk.root_chord, 0.006), "x_le {}", f.x_le_root);
                    if offset == 0.0 {
                        assert!(fin_overhang_warning(f, g.length).unwrap().starts_with("[IY-G512]"));
                        assert!(close(f.x_le_root + f.sweep + f.tip_chord - g.length, 0.02, 2.0 * dx));
                    } else {
                        assert!(fin_overhang_warning(f, g.length).is_none());
                    }
                }
            }
        }
    }

    #[test]
    fn fin_only_nose_end_keeps_the_mesh_origin() {
        let rk = SampleRocket { tip_chord: 0.14, ..Default::default() };
        let mesh = rk.mesh();
        let opt = ExtractOptions { nose_direction: Some(Vec3::new(1.0, 0.0, 0.0)), ..Default::default() };
        let g = extract(&mesh, &opt).unwrap();
        let dx = (rk.length + 0.02) / 600.0;
        assert!(close(g.length, rk.length, dx), "length {}", g.length);
        assert!(close(g.profile[0].x, 0.02, dx), "first body slice {}", g.profile[0].x);
        let tip = mesh.iter().flatten().max_by(|a, b| a.x.total_cmp(&b.x)).unwrap();
        assert!(g.frame.to_body(*tip).x.abs() < 1e-12);
        assert!(g.profile.iter().all(|p| p.x > 0.02));
        assert!(g.fins.unwrap().x_le_root < 0.04);
    }

    #[test]
    fn coarse_body_and_full_circumference_collar_are_not_trimmed() {
        let rk = SampleRocket { segments: 12, ..Default::default() };
        let g = extract(&rk.mesh(), &ExtractOptions::default()).unwrap();
        assert!(close(g.length, rk.length, 1e-12));
        assert_eq!(g.profile.len(), 600);
        let rk = SampleRocket { nozzle_length: 0.01, nozzle_radius: 0.08, ..Default::default() };
        let g = extract(&rk.mesh(), &ExtractOptions::default()).unwrap();
        assert!(close(g.length, rk.length + rk.nozzle_length, 1e-12));
        assert_eq!(g.profile.len(), 600);
        assert!(close(g.base_radius, rk.nozzle_radius, 0.0001));
        assert!(g.warnings.iter().any(|w| w.contains("IY-G507") && w.contains("a collar or ring")), "{:?}", g.warnings);
    }

    #[test]
    fn body_basis_is_right_handed_and_points_to_the_nose() {
        let fr = Frame { axis_point: [1.0, 2.0, 3.0], aft_direction: [0.0, 0.0, -1.0], nose_offset: 0.4 };
        let [ex, ey, ez] = fr.body_basis();
        assert!((ex.cross(ey) - ez).norm() < 1e-12);
        assert!((ex - Vec3::new(0.0, 0.0, 1.0)).norm() < 1e-12);
        // The nose tip sits at the body origin; a point 1 m aft has x = -1.
        let nose = Vec3::new(1.0, 2.0, 3.0 - 0.4);
        assert!(fr.to_body(nose).norm() < 1e-12);
        assert!((fr.to_body(nose + Vec3::new(0.0, 0.0, -1.0)).x + 1.0).abs() < 1e-12);
    }

    #[test]
    fn recovers_sample_rocket_in_arbitrary_orientation() {
        let rk = SampleRocket::default();
        let q = Quat { w: 0.8, x: 0.3, y: -0.4, z: 0.2 }.normalized().to_mat();
        let off = Vec3::new(1.0, -2.0, 0.5);
        // Scale to millimetres, rotate and translate, then scale back.
        let tris: Vec<Triangle> = rk.mesh().iter().map(|t| t.map(|v| q.mul_vec(v * 1000.0) + off)).collect();
        let tris: Vec<Triangle> = tris.iter().map(|t| t.map(|v| v * 0.001)).collect();
        let g = extract(&tris, &ExtractOptions::default()).unwrap();
        // Nose must be detected at the right end.
        let aft = Vec3::new(g.frame.aft_direction[0], g.frame.aft_direction[1], g.frame.aft_direction[2]);
        assert!(aft.dot(q.mul_vec(Vec3::new(1.0, 0.0, 0.0))) > 0.999);
        assert!(close(g.length, rk.length, 0.005), "length {}", g.length);
        assert!(close(g.ref_radius, rk.radius, 0.0005), "radius {}", g.ref_radius);
        assert!(close(g.nose.length, rk.nose_length, 0.03), "nose {}", g.nose.length);
        let f = g.fins.expect("fins detected");
        assert_eq!(f.count, 4);
        assert!(close(f.root_chord, rk.root_chord, 0.006), "root {}", f.root_chord);
        assert!(close(f.tip_chord, rk.tip_chord, 0.008), "tip {}", f.tip_chord);
        assert!(close(f.span, rk.span, 0.002), "span {}", f.span);
        assert!(close(f.sweep, rk.sweep, 0.008), "sweep {}", f.sweep);
        assert!(close(f.thickness, rk.thickness, 0.0008), "thickness {}", f.thickness);
        assert!(close(f.x_le_root, rk.length - rk.root_chord, 0.006), "x_le {}", f.x_le_root);
    }

    /// Rectangular fins (no sweep, tip chord = root chord) whose trailing edges are flush with the
    /// base: both chord edges are normal to the axis, and the extracted root and tip chords, sweep
    /// and leading edge must be those of the drawing (no edge pushed out by the linear
    /// extrapolation meant for swept edges).
    #[test]
    fn rectangular_fins_flush_with_the_base() {
        let rk = SampleRocket { tip_chord: 0.20, sweep: 0.0, ..Default::default() };
        let g = extract(&rk.mesh(), &ExtractOptions::default()).unwrap();
        let dx = g.length / 600.0;
        let f = g.fins.clone().expect("fins detected");
        assert!(close(f.root_chord, rk.root_chord, dx), "root {}", f.root_chord);
        assert!(close(f.tip_chord, rk.tip_chord, 2.0 * dx), "tip {}", f.tip_chord);
        assert!(f.sweep.abs() <= dx, "sweep {}", f.sweep);
        assert!(close(f.x_le_root, rk.length - rk.root_chord, dx), "x_le {}", f.x_le_root);
        assert!(fin_overhang_warning(&f, g.length).is_none());
    }

    /// The Basic Finner of examples/basic_finner (DREV-TM-9703 Fig. 2): four rectangular wedge fins of
    /// 1 x 1 calibre (30 mm), unswept, trailing edges flush with the base at 300 mm.
    #[test]
    fn basic_finner_fins_are_rectangular_and_end_at_the_base() {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/basic_finner/basic_finner.stl");
        let tris: Vec<Triangle> = crate::stl::read_stl(&path).unwrap().iter().map(|t| t.map(|v| v * 0.001)).collect();
        let opt = ExtractOptions { nose_direction: Some(Vec3::new(-1.0, 0.0, 0.0)), ..Default::default() };
        let g = extract(&tris, &opt).unwrap();
        assert!(close(g.length, 0.300, 1e-4), "length {}", g.length);
        let f = g.fins.clone().expect("fins detected");
        let dx = g.length / 600.0;
        assert_eq!(f.count, 4);
        assert!(close(f.root_chord, 0.030, dx), "root {}", f.root_chord);
        assert!(close(f.tip_chord, 0.030, 2.0 * dx), "tip {}", f.tip_chord);
        assert!(close(f.span, 0.030, dx), "span {}", f.span);
        assert!(f.sweep.abs() <= dx, "sweep {}", f.sweep);
        assert!(close(f.x_le_root, 0.270, dx), "x_le {}", f.x_le_root);
        assert!(fin_overhang_warning(&f, g.length).is_none(), "{:?}", fin_overhang_warning(&f, g.length));
    }

    /// The trailing-edge width of the Basic Finner wedge fin is the 2.4 mm (0.08 cal) of the drawing, not the mean
    /// thickness of the section (1.35 mm, the median width of the wedge over its chord). The width is read on the last
    /// slice of the root chord, whose centre lies 0.2 mm ahead of the edge (slice interval 0.5 mm), where the wedge is
    /// 0.08 x 0.2 mm = 0.016 mm thinner; with the tessellation of the STL the tolerance is 0.05 mm (2 %).
    #[test]
    fn basic_finner_trailing_edge_width_is_the_drawing_thickness() {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/basic_finner/basic_finner.stl");
        let tris: Vec<Triangle> = crate::stl::read_stl(&path).unwrap().iter().map(|t| t.map(|v| v * 0.001)).collect();
        let opt = ExtractOptions { nose_direction: Some(Vec3::new(-1.0, 0.0, 0.0)), ..Default::default() };
        let f = extract(&tris, &opt).unwrap().fins.expect("fins detected");
        let te = f.te_thickness.expect("the trailing-edge width is measured");
        assert!(close(te, 2.4e-3, 5e-5), "te_thickness {te}");
        assert_eq!(f.trailing_edge_thickness(), te);
        // The mean thickness of the wedge is about half the trailing-edge width.
        assert!(close(f.thickness, 1.35e-3, 5e-5) && te > 1.7 * f.thickness, "thickness {}", f.thickness);
    }

    /// Closed prism of the convex section polygon `(x, w)` (`w` across the fin) extruded from radius `r0` to `r1` along
    /// the radial direction at angle `phi` about the x axis.
    fn prism(section: &[(f64, f64)], phi: f64, r0: f64, r1: f64) -> Vec<Triangle> {
        let er = Vec3::new(0.0, phi.cos(), phi.sin());
        let et = Vec3::new(0.0, -phi.sin(), phi.cos());
        let p = |s: (f64, f64), r: f64| Vec3::new(s.0, 0.0, 0.0) + er * r + et * s.1;
        let n = section.len();
        let mut t = Vec::new();
        for i in 1..n - 1 {
            t.push([p(section[0], r0), p(section[i + 1], r0), p(section[i], r0)]);
            t.push([p(section[0], r1), p(section[i], r1), p(section[i + 1], r1)]);
        }
        for i in 0..n {
            let j = (i + 1) % n;
            t.push([p(section[i], r0), p(section[j], r0), p(section[j], r1)]);
            t.push([p(section[i], r0), p(section[j], r1), p(section[i], r1)]);
        }
        t
    }

    /// A fin section `(x, w)` polygon with the radii `(r0, r1)` of its prism.
    type Section = (Vec<(f64, f64)>, f64, f64);

    /// Sample body with four unswept fins (root chord 0.2 m, span 0.1 m, flush with the base) of the given section(s):
    /// each entry of `sections` is a prism between the radii `(r0, r1)` measured from the axis.
    fn finned_body(sections: &[Section]) -> Vec<Triangle> {
        let mut mesh = SampleRocket { fin_count: 0, ..Default::default() }.mesh();
        for k in 0..4 {
            let phi = PI / 4.0 + k as f64 * PI / 2.0;
            for (sec, r0, r1) in sections {
                mesh.extend(prism(sec, phi, *r0, *r1));
            }
        }
        mesh
    }

    /// A fin of constant thickness has the same width at the trailing edge as everywhere (the sample plate fin), also
    /// with a block of three times the thickness at the root that stands for a junction fillet: the fillet lies below
    /// 20 % of the span, outside the band of the trailing-edge width.
    #[test]
    fn plate_fin_has_the_trailing_edge_width_of_its_thickness_also_with_a_root_fillet() {
        let rk = SampleRocket::default();
        let g = extract(&rk.mesh(), &ExtractOptions::default()).unwrap();
        let f = g.fins.expect("fins detected");
        // The two widths come from different slices and sets of points, so they agree to the centring of the cluster
        // mid-plane (about 2e-8 m here), not to the rounding error; 1e-6 m is 0.03 % of the 4 mm.
        assert!(close(f.te_thickness.unwrap(), f.thickness, 1e-6), "te {:?} mean {}", f.te_thickness, f.thickness);
        assert!(close(f.te_thickness.unwrap(), rk.thickness, 1e-6), "te {:?}", f.te_thickness);

        let (x0, x1, h) = (1.3, 1.5, 0.002);
        let plate = (vec![(x0, -h), (x1, -h), (x1, h), (x0, h)], 0.045, 0.15);
        let fillet = (vec![(x0, -3.0 * h), (x1, -3.0 * h), (x1, 3.0 * h), (x0, 3.0 * h)], 0.045, 0.062);
        let f0 = extract(&finned_body(std::slice::from_ref(&plate)), &ExtractOptions::default()).unwrap().fins.expect("fins detected");
        let f1 = extract(&finned_body(&[plate, fillet]), &ExtractOptions::default()).unwrap().fins.expect("fins detected");
        assert!(close(f0.te_thickness.unwrap(), 2.0 * h, 1e-6), "plate te {:?}", f0.te_thickness);
        assert!(close(f1.te_thickness.unwrap(), 2.0 * h, 1e-6), "plate with fillet te {:?}", f1.te_thickness);
        // The mean thickness does not look past the fillet; the trailing-edge width does.
        assert!(f1.thickness > 2.5 * f0.thickness, "{} {}", f1.thickness, f0.thickness);
    }

    /// A pointed trailing edge has no face: the biconvex fin (thickness 8 mm at mid-chord, pointed at both edges) gives a
    /// trailing-edge width of the order of the lens thickness one half slice (1.25 mm of 200 mm) ahead of the edge,
    /// about 0.2 mm, which is a few percent of the mean thickness.
    #[test]
    fn a_pointed_trailing_edge_has_no_face() {
        let (x0, c, tmax) = (1.3, 0.2, 0.008);
        let xi: Vec<f64> = (0..=40).map(|i| i as f64 / 40.0).collect();
        let half = |x: f64| 0.5 * 4.0 * x * (1.0 - x) * tmax;
        let mut sec: Vec<(f64, f64)> = xi.iter().map(|&x| (x0 + c * x, -half(x))).collect();
        sec.extend(xi.iter().rev().skip(1).take(xi.len() - 2).map(|&x| (x0 + c * x, half(x))));
        let f = extract(&finned_body(&[(sec, 0.045, 0.15)]), &ExtractOptions::default()).unwrap().fins.expect("fins detected");
        let te = f.te_thickness.expect("measured");
        assert!(te < 0.35e-3 && te < 0.1 * f.thickness, "te {te} thickness {}", f.thickness);
        assert!(f.thickness > 4e-3, "thickness {}", f.thickness);
    }

    #[test]
    fn forward_swept_fin_keeps_negative_sweep() {
        let rk = SampleRocket { sweep: -0.03, ..Default::default() };
        let g = extract(&rk.mesh(), &ExtractOptions::default()).unwrap();
        let f = g.fins.expect("fins detected");
        assert!(close(f.sweep, rk.sweep, 0.008), "sweep {}", f.sweep);
        assert!(f.sweep < -0.01, "sweep {}", f.sweep);
    }

    #[test]
    fn cone_nose_joint_angle_and_three_fins() {
        let rk = SampleRocket { nose_shape: NoseShape::Cone, fin_count: 3, fin_offset_from_base: 0.05, ..Default::default() };
        let g = extract(&rk.mesh(), &ExtractOptions::default()).unwrap();
        let expect = (rk.radius / rk.nose_length).atan().to_degrees();
        assert!(close(g.nose.joint_half_angle_deg, expect, 0.5), "joint {}", g.nose.joint_half_angle_deg);
        assert!(close(g.nose.volume_ratio, 1.0 / 3.0, 0.03), "vr {}", g.nose.volume_ratio);
        let f = g.fins.unwrap();
        assert_eq!(f.count, 3);
        assert!(close(f.x_le_root, rk.length - 0.05 - rk.root_chord, 0.006));
    }

    use crate::sample::SampleRocket as Rk;

    /// Rotate the mesh so the nose points to -x (reversed relative to the sample mesh).
    fn reversed(tris: &[Triangle], length: f64) -> Vec<Triangle> {
        tris.iter().map(|t| t.map(|v| Vec3::new(length - v.x, v.y, -v.z))).collect()
    }

    fn check(rk: &Rk, mesh: &[Triangle], body_len: f64) -> Geometry {
        let g = extract(mesh, &ExtractOptions::default()).unwrap();
        let mesh_len = body_len;
        assert!(close(g.length, mesh_len, 0.01), "length {}", g.length);
        assert!(close(g.nose.length, rk.nose_length, 0.02), "nose {} vs {}", g.nose.length, rk.nose_length);
        let f = g.fins.as_ref().expect("fins");
        assert_eq!(f.count, rk.fin_count);
        let x_le = rk.length - rk.fin_offset_from_base - rk.root_chord;
        assert!(close(f.x_le_root, x_le, 0.01), "fin x_le {} vs {x_le}", f.x_le_root);
        g
    }

    #[test]
    fn boattail_gamma_separates_a_step_from_a_taper() {
        // Radii exact in binary, so that gamma = 1 is reached exactly.
        let b = |length| Boattail { length, r_fore: 0.5, r_aft: 0.25 };
        assert!(b(0.125).gamma() == 0.25 && b(0.125).is_step());
        // gamma = 1 (a 26.6 deg face) is the steepest taper, not a step.
        assert!(b(0.5).gamma() == 1.0 && !b(0.5).is_step());
        assert!(!b(1.0).is_step());
    }

    #[test]
    fn hemispherical_nose_with_long_boattail_is_oriented_correctly() {
        // Regression: this body was detected backwards (fins at x = 0.15 m).
        let rk = Rk {
            nose_shape: NoseShape::Hemisphere,
            nose_length: 0.05,
            boattail_length: 0.15,
            boattail_end_radius: 0.035,
            fin_offset_from_base: 0.15,
            ..Default::default()
        };
        let g = check(&rk, &rk.mesh(), rk.length);
        assert!(g.boattail.is_some());
        assert!(close(g.base_radius, 0.035, 0.002));
        assert!(g.warnings.is_empty(), "{:?}", g.warnings);
        // Reversed in the mesh: oriented correctly as well (nose length and fin position checked).
        let g2 = check(&rk, &reversed(&rk.mesh(), rk.length), rk.length);
        assert!(g2.warnings.is_empty(), "{:?}", g2.warnings);
    }

    #[test]
    fn reversed_sample_rocket_is_flipped_automatically() {
        let rk = Rk::default();
        let g = check(&rk, &reversed(&rk.mesh(), rk.length), rk.length);
        assert!(g.warnings.is_empty(), "{:?}", g.warnings);
        assert!(g.profile.first().unwrap().r < 0.02 && g.profile.last().unwrap().r > 0.045);
    }

    #[test]
    fn launch_lug_does_not_disturb_nose_or_fins() {
        let rk = Rk { lug_x: Some(0.8), ..Default::default() };
        let g = check(&rk, &rk.mesh(), rk.length);
        assert!(close(g.ref_radius, rk.radius, 0.0005), "radius {}", g.ref_radius);
        // Lug close to the nose.
        let rk = Rk { lug_x: Some(0.45), ..Default::default() };
        let g = check(&rk, &rk.mesh(), rk.length);
        assert!(close(g.ref_radius, rk.radius, 0.0005));
    }

    #[test]
    fn protruding_nozzle_keeps_nose_detection_and_warns() {
        let rk = Rk { nozzle_length: 0.06, nozzle_radius: 0.02, ..Default::default() };
        let g = check(&rk, &rk.mesh(), rk.length + rk.nozzle_length);
        assert!(close(g.ref_radius, rk.radius, 0.0005));
        assert!(g.warnings.iter().any(|w| w.contains("base radius")), "{:?}", g.warnings);
        // Reversed nozzle body is also recognised.
        let g = check(&rk, &reversed(&rk.mesh(), rk.length + rk.nozzle_length), rk.length + rk.nozzle_length);
        assert!(g.profile.first().unwrap().r < 0.02);
    }

    #[test]
    fn plausible_rocket_has_no_warnings_and_odd_proportions_warn() {
        let g = extract(&Rk::default().mesh(), &ExtractOptions::default()).unwrap();
        assert!(g.warnings.is_empty(), "{:?}", g.warnings);
        // A stubby body: length/diameter < 3.
        let rk = Rk { length: 0.28, nose_length: 0.1, root_chord: 0.08, tip_chord: 0.04, sweep: 0.03, span: 0.03, ..Default::default() };
        let g = extract(&rk.mesh(), &ExtractOptions::default()).unwrap();
        assert!(g.warnings.iter().any(|w| w.contains("length/diameter")), "{:?}", g.warnings);
    }

    #[test]
    fn explicit_nose_direction_is_respected_and_forward_fins_warn() {
        let rk = Rk::default();
        // Declare the nose at the tail end (+x; the true nose points to -x): no automatic flip, warning about the forward fins.
        let opt = ExtractOptions { nose_direction: Some(Vec3::new(1.0, 0.0, 0.0)), ..Default::default() };
        let g = extract(&rk.mesh(), &opt).unwrap();
        assert!(g.warnings.iter().any(|w| w.contains("forward half")), "{:?}", g.warnings);
    }
}
