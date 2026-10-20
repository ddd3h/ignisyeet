// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Near-wake refinement of the RANS mesh (`aero.cfd.wake_refinement`).
//!
//! The force RANS integrates on the base depends on the cells of the near wake behind it: on the mesh without the option the
//! cells grow by the growth of the size field from the layer top on the base, and the reversed-flow region closes too early.
//! With `wake_refinement = true` the RANS meshes get a box behind the base plane in which the target size of the size field
//! is capped (gmsh makes tetrahedra about [`REALISED_RATIO`] times the target size):
//!
//! * the box: from the base plane `x = L` to [`BOX_LENGTH`] reference diameters `d` behind it, out to [`BOX_RADIUS`] `d`
//!   from the axis, in body calibres so that the same shape scaled keeps the same box;
//! * the cap: `h_ref / CAP_DIVISOR`, `h_ref` the size of the tetrahedra of the mesh without the box in the zone
//!   [`ZONE_LENGTH`] `d` behind the base plane and within [`ZONE_RADIUS`] `d` of the axis ([`h_ref`]);
//! * the blend: the size is `min(F, cap + (growth - 1) dist)`, `F` the size field of the mesh without the box and `dist` the
//!   distance in the `(x, r)` plane to the box, set as the background size field of the tetrahedra and of the `y = 0`
//!   symmetry-plane surface ([`SCRIPT`] inside `bl_layer.py`, [`bl_layer_script`]).
//!
//! The wall mesh, the prism layer, the fin-tip edge refinement ([`crate::tip_edges`]) and the far field are those of the mesh
//! without the box. Without the option the parameters, the scripts and the meshes are those of a configuration without the
//! key, and the mesh hash is the same.
//!
//! # The size of the mesh without the box
//!
//! The size field of the tetrahedra starts at the size of the layer top (`top_size`) and grows by `growth - 1` per unit of
//! distance from the layer top. [`h_ref`] evaluates it in the zone, with the layer top behind the base at the column
//! thickness of the base (`base_thickness`) and along the body at the layer thickness, never below the wall size (the faces
//! of the layer top over the base are the wall triangles of the base, `wall_size` wide), and takes the median over the
//! tetrahedra of the zone (each point weighted by its volume over the cube of the size, the number of tetrahedra there). gmsh
//! realises a size field with tetrahedra about [`REALISED_RATIO`] times as large as the field (the median size of the
//! tetrahedra in a box of uniform target size is 1.27 to 1.28 times the target on the Basic Finner meshes), so the
//! estimate is that ratio times the median of the field. On the Basic Finner it is within 8 % of the median size of the
//! tetrahedra of the meshes without the box at all eight Mach numbers measured.
//!
//! All lengths follow the level of `size_factor` (the wall size, the size at the layer top and the growth are those of the
//! level), so the cap is the factor times the cap of the unscaled mesh; the box is geometry and stays.
//!
//! # Applicability
//!
//! The box starts at a base plane that faces the wake: the flat (or boat-tailed) base of a body of revolution. It is not
//! applied, and recorded as `not_applicable` with the reason, when
//!
//! * the base radius is below [`MIN_BASE_RADIUS_FRACTION`] of the reference radius: the extraction cannot tell a protruding
//!   nozzle from a strong boat-tail there (IY-G508), and the near wake of a nozzle does not start at the base plane;
//! * on the CAD B-rep, the base faces (planar aft-facing faces at the base plane whose centre lies within the base radius)
//!   cover less than [`MIN_BASE_COVERAGE`] of the base disk: a cavity or an opening in the base.
//!
//! The RANS cases have no jet (they are power-off), so a propulsive base does not occur in the CFD; a base with a nozzle
//! shows as one of the two cases above.

use crate::mesh::BlParams;
use crate::step_mesh::FaceInfo;
use crate::tip_edges::round_sig;
use geom::Geometry;
use serde::{Deserialize, Serialize};
use std::borrow::Cow;
use std::path::Path;

/// The size field of the box inside `bl_layer.py` (imported by [`bl_layer_script`]).
pub const SCRIPT: &str = include_str!("wake_box.py");
/// Length of the box behind the base plane, in reference diameters.
pub const BOX_LENGTH: f64 = 2.5;
/// Radius of the box about the axis, in reference diameters (the fin tips of the Basic Finner).
pub const BOX_RADIUS: f64 = 1.5;
/// Zone of the size of the mesh without the box: this many reference diameters behind the base plane ...
pub const ZONE_LENGTH: f64 = 2.0;
/// ... and within this many reference diameters of the axis.
pub const ZONE_RADIUS: f64 = 0.75;
/// The cap in the box is the size of the mesh without the box in the zone divided by this.
pub const CAP_DIVISOR: f64 = 1.5;
/// Median size of the tetrahedra gmsh makes over the target size of the field (1.27 to 1.28 in the boxes of uniform target
/// size of the wake-refined Basic Finner meshes).
pub const REALISED_RATIO: f64 = 1.275;
/// The base radius must be at least this fraction of the reference radius (the IY-G508 threshold of the extraction).
pub const MIN_BASE_RADIUS_FRACTION: f64 = 0.6;
/// CAD B-rep: the base faces must cover at least this fraction of the base disk.
pub const MIN_BASE_COVERAGE: f64 = 0.8;
/// Points of the zone along the axis and the radius at which [`h_ref`] evaluates the size field.
const ZONE_POINTS: (usize, usize) = (400, 150);
/// Field ids of the box in `bl_layer.py`: on the `y = 0` plane (fields 1 and 2 there) and in the volume (fields 1 to 3 and the
/// pairs `10 + 2 j`, `11 + 2 j` of the refined groups of the layer top).
pub const SURFACE_FIELD: i32 = 9;
pub const VOLUME_FIELD: i32 = 999;

/// `wake` in `params.json`: the box and the cap.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct WakeBox {
    /// Axial range of the box \[m\] (the base plane and `BOX_LENGTH d` behind it) and its radius \[m\].
    pub x0: f64,
    pub x1: f64,
    pub radius: f64,
    /// Largest target size of the size field in the box \[m\] (the tetrahedra come out about [`REALISED_RATIO`] times it).
    pub cap: f64,
    /// Growth of the size limit per unit of distance from the box (`growth - 1` of the level).
    pub grow: f64,
    /// The size of the mesh without the box in the zone \[m\] ([`h_ref`]).
    pub h_ref: f64,
}

/// The size field of the mesh without the box near the base: the inputs of [`h_ref`] (all lengths in metres, those of the
/// level).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Zone {
    /// Base plane `x = L` and base radius.
    pub base_x: f64,
    pub base_radius: f64,
    /// Reference diameter.
    pub diameter: f64,
    /// Thickness of the prism layer along the body and of its columns on the base.
    pub layer_thickness: f64,
    pub base_thickness: f64,
    /// Size at the layer top, wall size, growth per element row (`growth`, e.g. 1.2).
    pub top_size: f64,
    pub wall_size: f64,
    pub growth: f64,
}

fn segment_distance(p: (f64, f64), a: (f64, f64), b: (f64, f64)) -> f64 {
    let (vx, vy) = (b.0 - a.0, b.1 - a.1);
    let (wx, wy) = (p.0 - a.0, p.1 - a.1);
    let len2 = vx * vx + vy * vy;
    let s = if len2 > 0.0 { ((wx * vx + wy * vy) / len2).clamp(0.0, 1.0) } else { 0.0 };
    let (dx, dy) = (p.0 - (a.0 + s * vx), p.1 - (a.1 + s * vy));
    (dx * dx + dy * dy).sqrt()
}

/// The size of the tetrahedra of the mesh without the box in the zone ([`ZONE_LENGTH`] `d` behind the base plane, within
/// [`ZONE_RADIUS`] `d` of the axis), see the module documentation: [`REALISED_RATIO`] times the median over the tetrahedra
/// of `max(wall_size, top_size + (growth - 1) dist)`, `dist` the distance in the `(x, r)` plane to the layer top (the base
/// top at `base_thickness` behind the base plane, the corner of the layer, the body top at `layer_thickness` from the
/// body). Points inside the prism layer are left out. Rounded to 9 significant digits.
pub fn h_ref(z: &Zone) -> f64 {
    let (rb, t, tb) = (z.base_radius, z.layer_thickness, z.base_thickness);
    let g = z.growth - 1.0;
    let (nx, nr) = ZONE_POINTS;
    let (lx, lr) = (ZONE_LENGTH * z.diameter, ZONE_RADIUS * z.diameter);
    let mut pts: Vec<(f64, f64)> = Vec::with_capacity(nx * nr);
    for i in 0..nx {
        let x = (i as f64 + 0.5) / nx as f64 * lx;
        for j in 0..nr {
            let r = (j as f64 + 0.5) / nr as f64 * lr;
            // Inside the prism layer: the columns on the base and the corner of the layer.
            let in_base = x < tb && r <= rb;
            let in_corner = t > 0.0 && r > rb && r < rb + t && x < tb * (1.0 - (r - rb) / t);
            if in_base || in_corner {
                continue;
            }
            let d = segment_distance((x, r), (tb, 0.0), (tb, rb)).min(segment_distance((x, r), (tb, rb), (0.0, rb + t))).min(segment_distance(
                (x, r),
                (0.0, rb + t),
                (-lx, rb + t),
            ));
            let h = z.wall_size.max(z.top_size + g * d);
            // Volume r dr dx over the volume of a tetrahedron of size h: the number of tetrahedra there.
            pts.push((h, r / (h * h * h)));
        }
    }
    if pts.is_empty() {
        return round_sig(REALISED_RATIO * z.wall_size);
    }
    pts.sort_by(|a, b| a.0.total_cmp(&b.0));
    let total: f64 = pts.iter().map(|p| p.1).sum();
    let mut acc = 0.0;
    let mut median = pts[pts.len() - 1].0;
    for p in &pts {
        acc += p.1;
        if acc >= 0.5 * total {
            median = p.0;
            break;
        }
    }
    round_sig(REALISED_RATIO * median)
}

/// The box of the RANS mesh of the prism layer `bl` (of one Mach number) on the shape `geom`, with the wall size and the
/// growth of the level of `size_factor`.
pub fn request(geom: &Geometry, bl: &BlParams, level_wall_size: f64, growth: f64) -> WakeBox {
    let d = 2.0 * geom.ref_radius;
    let zone = Zone {
        base_x: geom.length,
        base_radius: geom.base_radius,
        diameter: d,
        layer_thickness: bl.thickness,
        base_thickness: bl.base_thickness,
        top_size: bl.top_size,
        wall_size: level_wall_size,
        growth,
    };
    let h = h_ref(&zone);
    WakeBox {
        x0: round_sig(geom.length),
        x1: round_sig(geom.length + BOX_LENGTH * d),
        radius: round_sig(BOX_RADIUS * d),
        cap: round_sig(h / CAP_DIVISOR),
        grow: round_sig(growth - 1.0),
        h_ref: h,
    }
}

/// Whether the box can be applied to the shape (see the module documentation).
#[derive(Debug, Clone, PartialEq)]
pub enum Applicability {
    Applicable,
    /// Why not.
    NotApplicable(String),
}

/// Fraction of the base disk (radius `base_radius` at the base plane `length`) covered by the base faces of a CAD B-rep:
/// the planar faces at the base plane (within `tol`) with an axial normal of either orientation (the base rule of the mesher)
/// whose centre of mass lies within the base radius. A base face
/// that holds the flush fin trailing-edge faces as well counts with its whole area.
pub fn base_coverage(faces: &[FaceInfo], length: f64, base_radius: f64, tol: f64) -> f64 {
    if base_radius <= 0.0 {
        return 0.0;
    }
    let area: f64 = faces
        .iter()
        .filter(|f| (f.centroid[0] - length).abs() <= tol && f.planar && f.normal[0].abs() > 0.9)
        .filter(|f| (f.centroid[1] * f.centroid[1] + f.centroid[2] * f.centroid[2]).sqrt() <= base_radius + tol)
        .map(|f| f.area)
        .sum();
    area / (std::f64::consts::PI * base_radius * base_radius)
}

/// Whether the shape `geom` has a base plane the box can start at; `base_coverage` is that of the CAD B-rep
/// ([`base_coverage`]), `None` for the rebuilt geometry (its base is a flat disk of the base radius).
pub fn applicability(geom: &Geometry, base_coverage: Option<f64>) -> Applicability {
    let ratio = if geom.ref_radius > 0.0 { geom.base_radius / geom.ref_radius } else { 0.0 };
    if ratio.is_nan() || ratio < MIN_BASE_RADIUS_FRACTION {
        return Applicability::NotApplicable(format!(
            "the base radius is {:.0} % of the reference radius, below {:.0} %: a protruding nozzle or a strong boat-tail, so no base plane of the body \
             starts the near wake",
            100.0 * ratio,
            100.0 * MIN_BASE_RADIUS_FRACTION
        ));
    }
    if let Some(c) = base_coverage {
        if c.is_nan() || c < MIN_BASE_COVERAGE {
            return Applicability::NotApplicable(format!(
                "the base faces of the CAD shape cover {:.0} % of the base disk, less than {:.0} %: a cavity or an opening in the base",
                100.0 * c,
                100.0 * MIN_BASE_COVERAGE
            ));
        }
    }
    Applicability::Applicable
}

/// Whether a mesh has the box (written as `applied`, `not_applicable`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum WakeStatus {
    /// The mesh has it.
    Applied,
    /// Asked for; the shape has no base plane the box can start at.
    #[default]
    NotApplicable,
}

impl WakeStatus {
    pub fn as_str(self) -> &'static str {
        match self {
            WakeStatus::Applied => "applied",
            WakeStatus::NotApplicable => "not_applicable",
        }
    }
}

/// Outcome of the near-wake refinement of one mesh (`wake_refinement` of the mesh statistics; RANS meshes of a configuration
/// that asks for it).
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct WakeRecord {
    pub status: WakeStatus,
    /// Why it was not applied.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reason: Option<String>,
    /// The box and the cap of an applied refinement \[m\].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub x0: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub x1: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub radius: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cap: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub h_ref: Option<f64>,
}

impl WakeRecord {
    pub fn applied(b: &WakeBox) -> Self {
        Self { status: WakeStatus::Applied, reason: None, x0: Some(b.x0), x1: Some(b.x1), radius: Some(b.radius), cap: Some(b.cap), h_ref: Some(b.h_ref) }
    }

    pub fn not_applicable(reason: impl Into<String>) -> Self {
        Self { status: WakeStatus::NotApplicable, reason: Some(reason.into()), ..Default::default() }
    }

    pub fn is_applied(&self) -> bool {
        self.status == WakeStatus::Applied
    }

    /// One line for the mesh report (`cfd-check --mesh`, the run's notes).
    pub fn summary(&self) -> String {
        match self.status {
            WakeStatus::Applied => format!(
                "near wake: target size at most {:.3} mm in x {:.4} to {:.4} m, r <= {:.4} m (tetrahedra about 1.27 times the target; about {:.3} mm \
                 there without the box)",
                self.cap.unwrap_or(0.0) * 1e3,
                self.x0.unwrap_or(0.0),
                self.x1.unwrap_or(0.0),
                self.radius.unwrap_or(0.0),
                self.h_ref.unwrap_or(0.0) * 1e3
            ),
            WakeStatus::NotApplicable => format!("near wake: not refined ({})", self.reason.as_deref().unwrap_or("")),
        }
    }
}

// ---- the script ------------------------------------------------------------------------------------------------------

/// The lines of `bl_layer.py` where the size field of the `y = 0` symmetry-plane surface becomes the background field ...
pub const ANCHOR_SURFACE: &str = "        f.setAsBackgroundMesh(2)\n    gmsh.option.setNumber(\"Mesh.MeshSizeExtendFromBoundary\", 1)\n    \
                                  gmsh.option.setNumber(\"Mesh.MeshSizeFromCurvature\", 0)\n";
const PATCH_SURFACE: &str = "        f.setAsBackgroundMesh(2)\n        import wake_box\n\n        wake_box.apply(f, p[\"wake\"], 2, 9)\n    \
                             gmsh.option.setNumber(\"Mesh.MeshSizeExtendFromBoundary\", 1)\n    gmsh.option.setNumber(\"Mesh.MeshSizeFromCurvature\", 0)\n";
/// ... and where the size field of the tetrahedra does.
pub const ANCHOR_VOLUME: &str = "    else:\n        f.setAsBackgroundMesh(2)\n    gmsh.option.setNumber(\"Mesh.MeshSizeExtendFromBoundary\", 1)\n    \
                                 gmsh.option.setNumber(\"Mesh.Algorithm3D\", int(p[\"algorithm3d\"]))\n";
const PATCH_VOLUME: &str =
    "    else:\n        f.setAsBackgroundMesh(2)\n    import wake_box\n\n    wake_box.apply(f, p[\"wake\"], 3 if groups else 2, 999)\n    \
                            print(\"wake refinement: %s\" % p[\"wake\"])\n    gmsh.option.setNumber(\"Mesh.MeshSizeExtendFromBoundary\", 1)\n    \
                            gmsh.option.setNumber(\"Mesh.Algorithm3D\", int(p[\"algorithm3d\"]))\n";

/// `bl_layer.py` for the box `wake`: the script itself without one, else the text of [`ANCHOR_SURFACE`] and
/// [`ANCHOR_VOLUME`] (each occurs once) extended by the calls of `wake_box.py`.
pub fn bl_layer_script(wake: Option<&WakeBox>) -> Cow<'static, str> {
    match wake {
        None => Cow::Borrowed(crate::mesh::BL_LAYER),
        Some(_) => Cow::Owned(crate::mesh::BL_LAYER.replacen(ANCHOR_SURFACE, PATCH_SURFACE, 1).replacen(ANCHOR_VOLUME, PATCH_VOLUME, 1)),
    }
}

/// Writes `bl_layer.py` for the box `wake` into `dir`, and `wake_box.py` next to it when there is one.
pub fn write_scripts(dir: &Path, wake: Option<&WakeBox>) -> std::io::Result<()> {
    std::fs::write(dir.join("bl_layer.py"), bl_layer_script(wake).as_bytes())?;
    if wake.is_some() {
        std::fs::write(dir.join("wake_box.py"), SCRIPT)?;
    }
    Ok(())
}

/// Adds the record `record` to the statistics file `path` of a mesh (`mesh_stats.json`), keeping the rest of it.
pub fn record_in_stats_file(path: &Path, record: &WakeRecord) {
    let Some(mut v) = std::fs::read_to_string(path).ok().and_then(|t| serde_json::from_str::<serde_json::Value>(&t).ok()) else { return };
    if let (Some(o), Ok(r)) = (v.as_object_mut(), serde_json::to_value(record)) {
        o.insert("wake_refinement".into(), r);
        if let Ok(t) = serde_json::to_string_pretty(&v) {
            let _ = std::fs::write(path, t);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The zone of the Basic Finner meshes without the box (wall size 1.5 mm, growth 1.2) at the layer of each Mach number
    /// (`top_size`, `base_thickness`, `thickness` of the prism layer), and the median edge-equivalent size of the tetrahedra
    /// of those meshes in the zone (x 0.300 to 0.360 m, r <= 22.5 mm) \[mm\].
    #[allow(clippy::approx_constant)] // Mach 2.718, not e
    const BASIC_FINNER: [(f64, f64, f64, f64, f64); 8] = [
        (1.077, 1.038552348670337e-3, 3.7492504475530493e-3, 6.227074444019693e-3, 2.286),
        (1.293, 1.0572193391340686e-3, 3.7492504475530493e-3, 6.339719491769515e-3, 2.287),
        (1.832, 9.271544666060062e-4, 3.7492504475530493e-3, 5.560298402342848e-3, 2.119),
        (2.375, 8.807831765298785e-4, 3.7492504475530493e-3, 5.282618276705889e-3, 2.064),
        (2.718, 9.361016316315389e-4, 3.7492504475530493e-3, 5.614766899733821e-3, 2.142),
        (3.147, 8.204279376141731e-4, 3.7492504475530493e-3, 4.92095246079661e-3, 1.960),
        (3.734, 8.440571889573101e-4, 3.7492504475530493e-3, 5.062958397525799e-3, 2.012),
        (4.3, 7.433736202078808e-4, 3.7492504475530493e-3, 4.459022163628534e-3, 1.873),
    ];

    fn zone(top: f64, tb: f64, t: f64) -> Zone {
        Zone { base_x: 0.3, base_radius: 0.015, diameter: 0.03, layer_thickness: t, base_thickness: tb, top_size: top, wall_size: 0.0015, growth: 1.2 }
    }

    #[test]
    fn the_size_estimate_is_within_ten_percent_of_the_basic_finner_meshes() {
        for (mach, top, tb, t, measured) in BASIC_FINNER {
            let h = h_ref(&zone(top, tb, t)) * 1e3;
            let ratio = h / measured;
            assert!((0.9..=1.1).contains(&ratio), "M {mach}: estimate {h:.3} mm against {measured} mm ({ratio:.3})");
        }
    }

    #[test]
    fn the_size_estimate_follows_the_level_and_the_shape_scale() {
        let (_, top, tb, t, _) = BASIC_FINNER[1];
        let z = zone(top, tb, t);
        let h = h_ref(&z);
        // The level of size_factor s: every size and the growth increment times s, the geometry and the layer thickness kept.
        for s in [0.5, 0.75, 2.0] {
            let zs = Zone { top_size: s * top, wall_size: s * z.wall_size, growth: 1.0 + s * (z.growth - 1.0), ..z };
            assert!((h_ref(&zs) / (s * h) - 1.0).abs() < 1e-6, "s {s}: {} against {}", h_ref(&zs), s * h);
        }
        // The shape and every length scaled by k: the estimate scales by k.
        let k = 3.0;
        let zk = Zone {
            base_x: k * z.base_x,
            base_radius: k * z.base_radius,
            diameter: k * z.diameter,
            layer_thickness: k * t,
            base_thickness: k * tb,
            top_size: k * top,
            wall_size: k * z.wall_size,
            growth: z.growth,
        };
        assert!((h_ref(&zk) / (k * h) - 1.0).abs() < 1e-6);
    }

    fn geom(base_radius: f64) -> Geometry {
        let mut g = geom::extract(&geom::sample::SampleRocket::default().mesh(), &geom::ExtractOptions::default()).unwrap();
        g.base_radius = base_radius;
        g
    }

    fn base_face(area: f64, centroid: [f64; 3], length: f64) -> FaceInfo {
        FaceInfo {
            tag: 1,
            kind: "Plane".into(),
            area,
            centroid: [length, centroid[1], centroid[2]],
            normal: [1.0, 0.0, 0.0],
            planar: true,
            width: 0.0,
            bbox: [length; 6],
            base: true,
        }
    }

    #[test]
    fn applicability_of_flat_boat_tailed_finless_and_baseless_shapes() {
        let g = geom(0.0);
        let r = g.ref_radius;
        // A flat base of the body radius, with or without fins: applicable.
        assert_eq!(applicability(&geom(r), None), Applicability::Applicable);
        let mut finless = geom(r);
        finless.fins = None;
        assert_eq!(applicability(&finless, None), Applicability::Applicable);
        // A boat-tailed base down to 70 % of the body radius: applicable.
        assert_eq!(applicability(&geom(0.7 * r), None), Applicability::Applicable);
        // No base plane (a closed tail) or one narrower than 60 % of the body radius: not applicable, with the reason.
        for rb in [0.0, 0.5 * r] {
            match applicability(&geom(rb), None) {
                Applicability::NotApplicable(why) => assert!(why.contains("base radius") && why.contains("60 %"), "{why}"),
                a => panic!("{rb}: {a:?}"),
            }
        }
        // A CAD base with a cavity: the base faces cover only the ring.
        let l = g.length;
        let disk = std::f64::consts::PI * r * r;
        let full = [base_face(disk, [l, 0.0, 0.0], l)];
        assert!((base_coverage(&full, l, r, 1e-4 * l) - 1.0).abs() < 1e-12);
        // The orientation of the normal of the face does not matter (the base rule of the mesher takes |n_x|).
        let inward = [FaceInfo { normal: [-1.0, 0.0, 0.0], ..base_face(disk, [l, 0.0, 0.0], l) }];
        assert!((base_coverage(&inward, l, r, 1e-4 * l) - 1.0).abs() < 1e-12);
        let side = [FaceInfo { normal: [0.0, 1.0, 0.0], ..base_face(disk, [l, 0.0, 0.0], l) }];
        assert_eq!(base_coverage(&side, l, r, 1e-4 * l), 0.0);
        assert_eq!(applicability(&geom(r), Some(base_coverage(&full, l, r, 1e-4 * l))), Applicability::Applicable);
        let ring = [base_face(0.6 * disk, [l, 0.0, 0.0], l)];
        match applicability(&geom(r), Some(base_coverage(&ring, l, r, 1e-4 * l))) {
            Applicability::NotApplicable(why) => assert!(why.contains("60 % of the base disk") && why.contains("cavity"), "{why}"),
            a => panic!("{a:?}"),
        }
        // Fin trailing-edge faces outside the base radius do not count; a face that holds them with the disk counts whole.
        let te = [base_face(0.6 * disk, [l, 0.0, 0.0], l), base_face(0.4 * disk, [l, 2.0 * r, 0.0], l)];
        assert!((base_coverage(&te, l, r, 1e-4 * l) - 0.6).abs() < 1e-12);
        let merged = [base_face(1.4 * disk, [l, 0.0, 0.0], l)];
        assert!(base_coverage(&merged, l, r, 1e-4 * l) > 1.0);
    }

    #[test]
    fn the_box_is_in_calibres_and_the_cap_follows_the_level() {
        let g = geom(0.0);
        let g = Geometry { base_radius: g.ref_radius, ..g };
        let atm = aero::atmosphere::AtmosphereModel::default().at(0.0);
        let o = crate::CfdOptions::rans();
        let bl = crate::mesh::bl_params(&o, &g, &atm, 2.0);
        let b = request(&g, &bl, o.level_wall_size(), 1.2);
        let d = 2.0 * g.ref_radius;
        assert!((b.x0 - g.length).abs() < 1e-9 && (b.x1 - g.length - 2.5 * d).abs() < 1e-9 && (b.radius - 1.5 * d).abs() < 1e-9);
        assert!((b.cap - b.h_ref / 1.5).abs() < 1e-9 * b.h_ref && (b.grow - 0.2).abs() < 1e-12, "{b:?}");
        // The level of size_factor 0.5: the cap halves, the box stays.
        let half = crate::CfdOptions { size_factor: 0.5, ..o.clone() };
        let blh = crate::mesh::bl_params(&half, &g, &atm, 2.0);
        let bh = request(&g, &blh, half.level_wall_size(), 1.0 + 0.5 * 0.2);
        assert!((bh.cap / b.cap - 0.5).abs() < 1e-6 && bh.x1 == b.x1 && bh.radius == b.radius, "{bh:?} {b:?}");
    }

    #[test]
    fn the_script_is_extended_only_with_a_box() {
        // Each anchor occurs once in bl_layer.py; without a box the script is bl_layer.py itself.
        assert_eq!(crate::mesh::BL_LAYER.matches(ANCHOR_SURFACE).count(), 1, "the surface anchor of the wake field must occur once in bl_layer.py");
        assert_eq!(crate::mesh::BL_LAYER.matches(ANCHOR_VOLUME).count(), 1, "the volume anchor of the wake field must occur once in bl_layer.py");
        assert!(matches!(bl_layer_script(None), Cow::Borrowed(s) if s == crate::mesh::BL_LAYER));
        let b = WakeBox { x0: 0.3, x1: 0.375, radius: 0.045, cap: 0.0015, grow: 0.2, h_ref: 0.00225 };
        let s = bl_layer_script(Some(&b));
        assert_eq!(s.matches("wake_box.apply(f, p[\"wake\"]").count(), 2);
        assert!(s.contains("wake_box.apply(f, p[\"wake\"], 2, 9)") && s.contains("wake_box.apply(f, p[\"wake\"], 3 if groups else 2, 999)"));
        // The ids of the script agree with the constants, and no other field of bl_layer.py uses them.
        assert!(s.contains(&format!(", {SURFACE_FIELD})")) && s.contains(&format!(", {VOLUME_FIELD})")));
        assert!(!crate::mesh::BL_LAYER.contains("f.add(\"MathEval\""));
        // Every key the module reads is a field of the box.
        let j = serde_json::to_value(&b).unwrap();
        for key in ["x0", "x1", "radius", "cap", "grow"] {
            assert!(SCRIPT.contains(&format!("wk[\"{key}\"]")) && j.get(key).is_some(), "{key}");
        }
    }

    #[test]
    fn the_record_reads_back_and_names_the_box_or_the_reason() {
        let b = WakeBox { x0: 0.3, x1: 0.375, radius: 0.045, cap: 0.001524, grow: 0.2, h_ref: 0.002286 };
        let r = WakeRecord::applied(&b);
        let j = serde_json::to_value(&r).unwrap();
        assert_eq!(j["status"], "applied");
        assert_eq!(serde_json::from_value::<WakeRecord>(j).unwrap(), r);
        assert!(r.summary().contains("1.524 mm") && r.summary().contains("0.3750 m"), "{}", r.summary());
        let n = WakeRecord::not_applicable("no base");
        let j = serde_json::to_value(&n).unwrap();
        assert_eq!(j, serde_json::json!({"status": "not_applicable", "reason": "no base"}));
        assert!(n.summary().contains("not refined (no base)"));
    }
}
