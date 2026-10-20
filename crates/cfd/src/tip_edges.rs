// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Fin-tip edge refinement of the RANS mesh of a CAD B-rep (`surface = "step"`, `aero.cfd.tip_refinement`).
//!
//! The normal force of a fin depends on the flow round its sharp tip edges, which the wall size alone resolves with one
//! or two cells across a thin flat tip face. The RANS mesh of the CAD B-rep therefore refines the boundary curves of the
//! fin tip faces to [`tip_size`] and grades the size from there by the growth of the wall size field; everything else
//! (leading edges, fin and body faces, base, far field, the prism layer law) is that of the unrefined mesh.
//! `tip_edges.py` ([`SCRIPT`]) builds the size field inside `mesh_step.py` ([`mesh_script`]).
//!
//! # The fin tip face
//!
//! [`select`] reads the faces of the prepared shape ([`FaceInfo`] of `step_report.json`) and the fin set extracted from the
//! rocket geometry (tip radius `r_tip = body_radius + span`, the axial range of the tip chord `x_le_root + sweep` to
//! `x_le_root + sweep + tip_chord`). A face that is not a base face is a fin tip face when
//!
//! 1. it is planar (the planar test of the prepare stage),
//! 2. it lies at the fin tips along the axis: its axial extent overlaps the range of the tip chord, widened by
//!    [`TIP_RADIUS_SPAN_FRACTION`] of the span (a rail guide or a lug standing as high as the fins lies elsewhere),
//! 3. it lies at the tip radius: its radial range (the corners of its bounding box projected on `e_r`, the unit vector from
//!    the body axis to its centre of mass) reaches `r_tip` within [`TIP_RADIUS_SPAN_FRACTION`] of the span, and it lies in
//!    the outer half of the span (its radial range starts at least half the span above the root; a highly swept flat
//!    leading edge reaches the tip radius as well, but from the root),
//! 4. its normal is radial: `|n . e_r| >= cos 10 deg` ([`RADIAL_COS`]); a tip that rises along the chord (a tilted tip face)
//!    qualifies up to this tilt, because condition 3 takes the radial range of the face, not its centre,
//! 5. it is narrow: its width `2 area / perimeter` is at most [`MAX_WIDTH_WALL_SIZES`] wall sizes (a wider face is
//!    resolved across by the wall mesh),
//! 6. it runs along the tip chord: the faces that pass 1 to 5 are grouped into coplanar patches that touch each other (a
//!    tip face split into patches by the CAD), and the axial extent of the group is at least [`MIN_CHORD_FRACTION`] of the
//!    tip chord and at least [`MIN_LENGTH_WALL_SIZES`] wall sizes; every patch of such a group is selected.
//!
//! Every threshold is a ratio of lengths of the shape or of `wall_size` (the unscaled option, like the other gates on the
//! geometry, so every level of a grid study selects the same faces): the same shape scaled by `s` with `wall_size` scaled by
//! `s` selects the same faces. A rocket without fins is not refined and nothing is said; a shape with fins but no tip face is
//! not refined, with a note that says what the planar faces at the fin tips are (tilted more than 10 degrees, radial but
//! below the tip radius, wider than two wall sizes, too short along the axis, or none at all: pointed or rounded tips).
//! Either way the parameters, the scripts and the mesh are those of the unrefined mesh.
//!
//! # Edge size
//!
//! [`tip_size`] is [`TIP_SIZE_RATIO`] times the wall size of the level of `size_factor`, rounded to 9 significant digits:
//! 0.14 mm on the 1.5 mm wall of the Basic Finner at every Mach number. It follows the wall size because the height of the
//! last prism layer (the layer top the tetrahedra sit on) does, so the size jump between the last layer and the tetrahedra
//! over the tip curves stays bounded at any scale. `min_size` follows the smallest face of the whole shape (a lug can set
//! it) and the width of a tip face can be arbitrarily small, so neither keeps that jump bounded.
//!
//! # Quality rule and fallback
//!
//! A refined mesh is used only when it passes [`judge`]: the 99th percentile of the size jump at the layer top at most
//! [`RULE_TOP_RATIO_P99`], the layer-top faces with a jump above 10 at most [`RULE_TOP_ABOVE_10_FRACTION`] of them, and the
//! smallest SICN of the tetrahedra near the fin tips ([`zone_boxes`]) at least [`RULE_SICN_FLOOR`] or at least that of the
//! unrefined mesh of the same Mach number in the same place (built for the comparison only when the floor is not met). The
//! SICN is taken near the tips because the smallest SICN of the whole mesh is one to three flat tetrahedra away from them
//! (in front of the fin roots on the Basic Finner), whose value changes with any change of the mesher's input whatever the
//! tips are. The rule as it stands counts the 0.12 mm mesh of the study at M 1.293 as clean, which the study did not: its
//! only violation was a tetrahedron at a fin root (SICN 0.0035), and its smallest SICN near the tips is 0.044. When gmsh
//! crashes the mesher is run again in the order of
//! [`attempts`]; the first mesh that comes out is judged ([`run_chain`]). A mesh that fails the rule, gmsh crashing in every
//! attempt, running out of memory or any other failure of the refined mesh gives the unrefined mesh and the warning IY-F516;
//! the refinement alone never fails a run. The outcome is recorded per mesh ([`TipRecord`]).

use crate::mesh::MeshStats;
use crate::step_mesh::FaceInfo;
use geom::FinSet;
use serde::{Deserialize, Serialize};

/// The size field of the tip curves inside `mesh_step.py` (imported by [`mesh_script`]).
pub const SCRIPT: &str = include_str!("tip_edges.py");
/// Edge size of the tip curves in wall sizes: 0.14 mm on the 1.5 mm wall of the Basic Finner.
pub const TIP_SIZE_RATIO: f64 = 0.14 / 1.5;
/// A tip face faces radially outward within 10 degrees: `cos 10 deg`.
pub const RADIAL_COS: f64 = 0.984_807_753_012_208;
/// A tip face reaches the tip radius `body_radius + span` within this fraction of the span, and its axial extent overlaps
/// the range of the tip chord within this fraction of the span.
pub const TIP_RADIUS_SPAN_FRACTION: f64 = 0.05;
/// A tip face lies above this fraction of the span from the root.
pub const OUTER_SPAN_FRACTION: f64 = 0.5;
/// Patches of one tip face: their planes agree within this fraction of the span, their bounding boxes touch within it.
pub const PATCH_SPAN_FRACTION: f64 = 0.01;
/// A tip face spans at least this fraction of the tip chord along the axis ...
pub const MIN_CHORD_FRACTION: f64 = 0.5;
/// ... and at least this many wall sizes (a pointed tip has no tip face of that length).
pub const MIN_LENGTH_WALL_SIZES: f64 = 2.0;
/// A tip face is at most this many wall sizes wide (`2 area / perimeter`).
pub const MAX_WIDTH_WALL_SIZES: f64 = 2.0;
/// Points per curve of the distance field of the tip curves.
pub const SAMPLING: usize = 3000;
/// Quality rule: largest 99th percentile of the size jump at the layer top.
pub const RULE_TOP_RATIO_P99: f64 = 20.28;
/// Quality rule: largest share of the layer-top faces with a size jump above 10 (1 304 of the 79 329 faces of the mesh the
/// rule was fixed on).
pub const RULE_TOP_ABOVE_10_FRACTION: f64 = 0.0165;
/// Quality rule: the smallest SICN of the tetrahedra near the fin tips ([`zone_boxes`]) that a refined mesh may have without
/// comparing it with the unrefined mesh. It is the lowest such minimum of the unrefined Basic Finner meshes measured (the
/// tip zone of the eight Mach numbers: 0.0184 at M 1.293, the others 0.023 to 0.073), so a refined mesh that is at least as
/// good near the tips as the worst unrefined one passes without the comparison; the refined meshes of the study that passed
/// its rule have 0.024 to 0.072 there, the 0.07 mm meshes that did not 0.011 and 0.013.
pub const RULE_SICN_FLOOR: f64 = 0.018;
/// Relative changes of the edge size of the second and third attempt.
pub const SIZE_PERTURBATIONS: [f64; 2] = [1e-6, 2e-6];

/// A fin tip face of the prepared shape: what the mesher needs to find it (or its halves) in the meshed domain.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TipFace {
    /// Tag of the face in the prepared shape (`step_report.json`).
    pub tag: i64,
    /// Unit normal, a point of its plane (the centre of mass) and the bounding box `[xmin, ymin, zmin, xmax, ymax, zmax]`.
    pub normal: [f64; 3],
    pub point: [f64; 3],
    pub bbox: [f64; 6],
    /// `2 area / perimeter` \[m\].
    pub width: f64,
}

/// `tip_refine` in `params.json`: the tip faces and the edge size of their boundary curves.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TipRefine {
    /// Edge size of the tip curves \[m\].
    pub size: f64,
    /// Points per curve of the distance field.
    pub sampling: usize,
    pub faces: Vec<TipFace>,
}

/// What [`select`] found.
#[derive(Debug, Clone, PartialEq)]
pub enum Selection {
    /// The rocket has no fins: nothing to refine and nothing to say.
    NoFins,
    /// Fins, but no face of the shape is a fin tip face; why.
    NoTipFace(String),
    /// The fin tip faces of the shape.
    Faces(Vec<TipFace>),
}

fn norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

/// The radial range `[r_lo, r_hi]` of a face: its centre of mass `c` at radius `r` plus the corners of its bounding box
/// projected on `e_r` (the unit vector from the axis to `c` in the `y-z` plane).
fn radial_range(c: [f64; 3], r: f64, bbox: &[f64; 6]) -> (f64, f64) {
    let (ey, ez) = (c[1] / r, c[2] / r);
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for y in [bbox[1], bbox[4]] {
        for z in [bbox[2], bbox[5]] {
            let d = (y - c[1]) * ey + (z - c[2]) * ez;
            lo = lo.min(r + d);
            hi = hi.max(r + d);
        }
    }
    (lo, hi)
}

/// Whether two candidate faces are patches of one tip face: their planes agree and their bounding boxes touch.
fn same_tip_face(a: &TipFace, b: &TipFace, tol: f64) -> bool {
    let dot = a.normal[0] * b.normal[0] + a.normal[1] * b.normal[1] + a.normal[2] * b.normal[2];
    let off = (0..3).map(|k| (b.point[k] - a.point[k]) * a.normal[k]).sum::<f64>();
    let touch = (0..3).all(|k| a.bbox[k] <= b.bbox[k + 3] + tol && b.bbox[k] <= a.bbox[k + 3] + tol);
    dot.abs() >= 1.0 - 1e-6 && off.abs() <= tol && touch
}

/// The fin tip faces among `faces` (see the module documentation) for the fin set `fins` and the wall size `wall_size` of
/// the options (not of the level).
pub fn select(faces: &[FaceInfo], fins: Option<&FinSet>, wall_size: f64) -> Selection {
    let Some(f) = fins.filter(|f| f.count > 0 && f.span > 0.0) else { return Selection::NoFins };
    let r_tip = f.body_radius + f.span;
    let (tol, r_outer) = (TIP_RADIUS_SPAN_FRACTION * f.span, f.body_radius + OUTER_SPAN_FRACTION * f.span);
    let (x_tip0, x_tip1) = (f.x_le_root + f.sweep, f.x_le_root + f.sweep + f.tip_chord.max(0.0));
    let min_len = (MIN_CHORD_FRACTION * f.tip_chord).max(MIN_LENGTH_WALL_SIZES * wall_size);
    let max_width = MAX_WIDTH_WALL_SIZES * wall_size;
    let (mut tilted, mut off_radius, mut wide) = (0usize, 0usize, 0usize);
    let mut candidates: Vec<TipFace> = Vec::new();
    for face in faces.iter().filter(|x| !x.base && x.planar) {
        let (c, n) = (face.centroid, face.normal);
        let (r, nn) = (c[1].hypot(c[2]), norm(n));
        if r <= 0.0 || nn <= 0.0 || r.is_nan() || nn.is_nan() {
            continue;
        }
        // Planar faces at the fin tips along the axis and in the outer half of the span: the faces the note speaks of.
        let (r_lo, r_hi) = radial_range(c, r, &face.bbox);
        if face.bbox[3] < x_tip0 - tol || face.bbox[0] > x_tip1 + tol || r_lo < r_outer {
            continue;
        }
        let radial = ((n[1] * c[1] + n[2] * c[2]) / (r * nn)).abs() >= RADIAL_COS;
        let at_radius = r_lo - tol <= r_tip && r_tip <= r_hi + tol;
        match (at_radius, radial) {
            (true, true) if face.width > max_width => wide += 1,
            (true, true) => candidates.push(TipFace { tag: face.tag, normal: n.map(|v| v / nn), point: c, bbox: face.bbox, width: face.width }),
            (true, false) => tilted += 1,
            (false, true) => off_radius += 1,
            (false, false) => {}
        }
    }
    // Patches of one tip face (coplanar, touching) are judged together along the axis.
    let tol_patch = PATCH_SPAN_FRACTION * f.span;
    let mut group: Vec<usize> = (0..candidates.len()).collect();
    fn root(g: &mut [usize], mut i: usize) -> usize {
        while g[i] != i {
            g[i] = g[g[i]];
            i = g[i];
        }
        i
    }
    for i in 0..candidates.len() {
        for j in i + 1..candidates.len() {
            if same_tip_face(&candidates[i], &candidates[j], tol_patch) {
                let (a, b) = (root(&mut group, i), root(&mut group, j));
                group[a.max(b)] = a.min(b);
            }
        }
    }
    let roots: Vec<usize> = (0..candidates.len()).map(|i| root(&mut group, i)).collect();
    let extent = |g: usize| {
        let members = candidates.iter().zip(&roots).filter(|(_, r)| **r == g).map(|(c, _)| c);
        let (lo, hi) = members.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), c| (lo.min(c.bbox[0]), hi.max(c.bbox[3])));
        hi - lo
    };
    let long: Vec<bool> = roots.iter().map(|&g| extent(g) >= min_len).collect();
    let short = long.iter().filter(|l| !**l).count();
    let out: Vec<TipFace> = candidates.into_iter().zip(&long).filter(|(_, l)| **l).map(|(c, _)| c).collect();
    if !out.is_empty() {
        return Selection::Faces(out);
    }
    let at = format!("at the fin tips (x {x_tip0:.4} to {x_tip1:.4} m, radius {r_tip:.4} m)");
    if tilted + off_radius + wide + short == 0 {
        return Selection::NoTipFace(format!("no planar face of the CAD shape lies {at}: the tips are pointed or rounded"));
    }
    let mut found = Vec::new();
    if tilted > 0 {
        found.push(format!("{tilted} planar face(s) tilted more than 10 degrees from the radial direction"));
    }
    if off_radius > 0 {
        found.push(format!("{off_radius} radial planar face(s) that do not reach the tip radius"));
    }
    if wide > 0 {
        found.push(format!("{wide} face(s) wider than 2 wall_size = {max_width:.3e} m (the wall mesh resolves them)"));
    }
    if short > 0 {
        found.push(format!("{short} face(s) shorter along the axis than {min_len:.3e} m (half the tip chord, at least 2 wall_size)"));
    }
    Selection::NoTipFace(format!("{at} the CAD shape has {}, but no tip face to refine", found.join(", ")))
}

/// `v` rounded to 9 significant digits: the edge sizes differ by whole digits, never by the last bit of a product.
pub fn round_sig(v: f64) -> f64 {
    format!("{v:.8e}").parse().unwrap_or(v)
}

/// Edge size of the tip curves for the wall size `level_wall_size` of the level of `size_factor` \[m\].
pub fn tip_size(level_wall_size: f64) -> f64 {
    round_sig(TIP_SIZE_RATIO * level_wall_size)
}

/// The request of the mesh: the tip faces with the edge size of `level_wall_size`.
pub fn request(faces: Vec<TipFace>, level_wall_size: f64) -> TipRefine {
    TipRefine { size: tip_size(level_wall_size), sampling: SAMPLING, faces }
}

// ---- the script ------------------------------------------------------------------------------------------------------

/// The lines of `mesh_step.py` (prism layer branch) between the size field and the prism layer; [`mesh_script`] puts the
/// tip field after the size field and takes it away again after the surface mesh.
pub const ANCHOR: &str = "    size_field(wall + cap)\n    t1 = time.time()\n    surface_mesh()\n\n    bl_layer.build(\n";
const PATCH: &str =
    "    size_field(wall + cap)\n    import tip_edges\n\n    tip_edges.apply(p, wall, face_plane)\n    t1 = time.time()\n    surface_mesh()\n    tip_edges.restore()\n\n    bl_layer.build(\n";

/// `mesh_step.py` (`base`) with the tip refinement: the text of [`ANCHOR`] (which occurs once) extended by the calls of
/// `tip_edges.py`. The unrefined mesh is made with `base` itself.
pub fn mesh_script(base: &str) -> String {
    base.replacen(ANCHOR, PATCH, 1)
}

// ---- quality rule ------------------------------------------------------------------------------------------------------

/// The boxes of the SICN criterion of the rule: the bounding boxes of the tip faces of `req`, enlarged by the distance up to
/// which the refinement changes the mesh: the thickness of the prism layer, the distance over which the size grows from the
/// tip size to the wall size (`level_wall_size`, growth `growth` per element row) and two tetrahedra of the layer top.
pub fn zone_boxes(req: &TipRefine, layer_thickness: f64, level_wall_size: f64, growth: f64, top_size: f64) -> Vec<[f64; 6]> {
    let m = layer_thickness + (level_wall_size - req.size).max(0.0) / (growth - 1.0) + 2.0 * top_size;
    req.faces.iter().map(|f| [f.bbox[0] - m, f.bbox[1] - m, f.bbox[2] - m, f.bbox[3] + m, f.bbox[4] + m, f.bbox[5] + m]).collect()
}

/// The quantities of the quality rule of a refined mesh.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct RuleMetrics {
    /// 99th percentile of the size jump at the layer top (tetrahedron height over last layer height, or the inverse).
    pub top_ratio_p99: f64,
    /// Faces at the layer top that carry a tetrahedron, and those with a size jump above 10.
    pub top_faces: usize,
    pub top_faces_above_10: usize,
    /// Smallest SICN of the tetrahedra near the fin tips ([`zone_boxes`]) (`None`: no tetrahedron lies there) and their number.
    pub sicn_min_tips: Option<f64>,
    pub tets_near_tips: usize,
    /// The same of the unrefined mesh of the same Mach number, when it was compared.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sicn_min_tips_unrefined: Option<f64>,
    /// Smallest SICN of all tetrahedra of the mesh (not part of the rule: it is one cell, set away from the tips).
    pub sicn_min: f64,
}

/// The decision of [`judge`].
#[derive(Debug, Clone, PartialEq)]
pub enum Verdict {
    Pass,
    /// Why not.
    Fail(String),
    /// The SICN floor is not met near the tips: the unrefined mesh of the same Mach number decides.
    NeedsUnrefined,
}

/// The quality rule (see the module documentation) on the statistics of a refined mesh: `tips` is the smallest SICN of the
/// tetrahedra near the fin tips and their number ([`zone_boxes`]), `tips_unrefined` the smallest SICN of the unrefined mesh
/// of the same Mach number in the same boxes, when it is known.
pub fn judge(stats: &MeshStats, tips: (f64, usize), tips_unrefined: Option<f64>) -> (Option<RuleMetrics>, Verdict) {
    let Some(q) = &stats.quality_counts else {
        return (None, Verdict::Fail(format!("its quality counts could not be computed ({})", stats.analysis_error.as_deref().unwrap_or("not recorded"))));
    };
    let m = RuleMetrics {
        top_ratio_p99: stats.bl_top_ratio_p99,
        top_faces: q.bl_top_faces,
        top_faces_above_10: q.bl_top_faces_above_10,
        sicn_min_tips: (tips.1 > 0 && tips.0.is_finite()).then_some(tips.0),
        tets_near_tips: tips.1,
        sicn_min_tips_unrefined: tips_unrefined.filter(|u| u.is_finite()),
        sicn_min: q.sicn_min,
    };
    let mut fails = Vec::new();
    if q.bl_top_faces == 0 {
        fails.push("it has no faces at the layer top".to_string());
    }
    if m.top_ratio_p99.is_nan() || m.top_ratio_p99 > RULE_TOP_RATIO_P99 {
        fails.push(format!("99 % of the size jumps at the layer top are within {:.2}, more than {RULE_TOP_RATIO_P99}", m.top_ratio_p99));
    }
    if q.bl_top_faces_above_10 as f64 > RULE_TOP_ABOVE_10_FRACTION * q.bl_top_faces as f64 {
        fails.push(format!(
            "{} of {} faces at the layer top ({:.2} %) have a size jump above 10, more than {} %",
            q.bl_top_faces_above_10,
            q.bl_top_faces,
            100.0 * q.bl_top_faces_above_10 as f64 / q.bl_top_faces.max(1) as f64,
            100.0 * RULE_TOP_ABOVE_10_FRACTION
        ));
    }
    let Some(near) = m.sicn_min_tips else {
        fails.push("no tetrahedron lies near the fin tips".to_string());
        return (Some(m), Verdict::Fail(fails.join("; ")));
    };
    if !fails.is_empty() {
        return (Some(m), Verdict::Fail(fails.join("; ")));
    }
    if near >= RULE_SICN_FLOOR {
        return (Some(m), Verdict::Pass);
    }
    match m.sicn_min_tips_unrefined {
        None => (Some(m), Verdict::NeedsUnrefined),
        Some(u) if near >= u => (Some(m), Verdict::Pass),
        Some(u) => {
            let why = format!(
                "the smallest SICN of the tetrahedra near the fin tips, {near:.5}, is below {RULE_SICN_FLOOR} and below the {u:.5} of the mesh without the refinement"
            );
            (Some(m), Verdict::Fail(why))
        }
    }
}

/// The rule and the attempts as text: part of the hash of a request ([`crate::step_mesh::step_mesh_hash`]), so that a mesh
/// accepted or a fallback decided under another rule is not reused.
pub fn rule_key() -> String {
    format!(
        "p99 <= {RULE_TOP_RATIO_P99}; above 10 <= {RULE_TOP_ABOVE_10_FRACTION}; tip SICN >= {RULE_SICN_FLOOR} or >= unrefined; \
         zone = bbox + layer + (wall - size) / (growth - 1) + 2 top_size; attempts HXT, HXT x (1 + {SIZE_PERTURBATIONS:?}), Delaunay"
    )
}

/// Version of the classification of the failures of the mesher ([`classify_failure`]) and of the reasons a fallback records:
/// raise it when either changes, so that a remembered fallback ([`crate::step_mesh`]) is tried again. It is not part of
/// [`rule_key`]: it does not change a mesh that is accepted, so an accepted refined mesh keeps its hash.
pub const CLASSIFIER_VERSION: u32 = 2;

// ---- attempts and fallback ---------------------------------------------------------------------------------------------

/// One run of the mesher: the edge size and the 3D algorithm of gmsh (10 HXT, 1 Delaunay).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Attempt {
    pub size: f64,
    pub algorithm3d: u32,
}

impl Attempt {
    pub fn describe(&self) -> String {
        format!("{} with {:.8e} m", if self.algorithm3d == 1 { "Delaunay" } else { "HXT" }, self.size)
    }
}

/// The attempts in order: HXT at `size`, HXT at `size` changed by each of [`SIZE_PERTURBATIONS`] (whether HXT aborts is a
/// chaotic function of its input, so a change in the sixth digit gives another chance), and the Delaunay algorithm at `size`
/// (slower; the algorithm the product falls back to when HXT fails).
pub fn attempts(size: f64) -> Vec<Attempt> {
    let mut v = vec![Attempt { size, algorithm3d: 10 }];
    v.extend(SIZE_PERTURBATIONS.iter().map(|e| Attempt { size: round_sig(size * (1.0 + e)), algorithm3d: 10 }));
    v.push(Attempt { size, algorithm3d: 1 });
    v
}

/// How a run of the mesher failed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Failure {
    /// gmsh was killed by a signal other than 9, its 3D mesher failed, or the process ended without a coded error and
    /// without a Python traceback: another attempt may mesh.
    Crash,
    /// Killed by signal 9 (the out-of-memory killer): a refined mesh does not fit.
    OutOfMemory,
    /// Anything else (the prism layer, the shape): another attempt does not help.
    Other,
}

/// The kind of failure of the mesher from the text of its error `msg` and its log `log`: a failure without a code of the
/// script (`IY-F010`) is a crash only when the log holds no Python traceback (an error in the scripts is not retried).
pub fn classify_failure(msg: &str, log: &str) -> Failure {
    let traceback = |t: &str| t.contains("Traceback (most recent call last)");
    if msg.contains("killed by signal 9") {
        Failure::OutOfMemory
    } else if msg.contains("[IY-F011]") || msg.contains("[IY-F036]") || (msg.contains("[IY-F010]") && !traceback(log) && !traceback(msg)) {
        Failure::Crash
    } else {
        Failure::Other
    }
}

/// One attempt as recorded.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AttemptRecord {
    pub size: f64,
    pub algorithm3d: u32,
    /// `accepted`, `rejected: <why>`, `crashed: <error>`, `out of memory: <error>` or `failed: <error>`.
    pub outcome: String,
}

/// The end of [`run_chain`].
#[derive(Debug)]
pub enum ChainEnd<T> {
    /// The mesh of `attempt` passed the rule.
    Accepted { attempt: Attempt, mesh: T },
    /// No refined mesh is used; why.
    Fallback(String),
}

/// Runs the attempts of [`attempts`] with `run` until one gives a mesh, and judges that mesh with `judge`: accepted, or the
/// fallback with the reason. `run` returns the error of a failed attempt with its kind ([`classify_failure`]). A crash
/// ([`Failure::Crash`]) goes on with the next attempt; running out of memory or another failure ends the chain. `log` gets
/// one record per attempt run.
pub fn run_chain<T>(
    size: f64,
    mut run: impl FnMut(&Attempt) -> Result<T, (String, Failure)>,
    mut judge: impl FnMut(&T) -> Result<(), String>,
    log: &mut Vec<AttemptRecord>,
) -> ChainEnd<T> {
    let all = attempts(size);
    let mut crashed = Vec::new();
    // The attempts that crashed before the one that ends the chain, for its reason.
    let before = |crashed: &Vec<String>| if crashed.is_empty() { String::new() } else { format!("gmsh crashed with {}; then ", crashed.join(", ")) };
    for a in &all {
        let record = |outcome: String| AttemptRecord { size: a.size, algorithm3d: a.algorithm3d, outcome };
        match run(a) {
            Ok(mesh) => {
                return match judge(&mesh) {
                    Ok(()) => {
                        log.push(record("accepted".into()));
                        ChainEnd::Accepted { attempt: *a, mesh }
                    }
                    Err(why) => {
                        log.push(record(format!("rejected: {why}")));
                        ChainEnd::Fallback(format!("{}the refined mesh ({}) fails the quality rule: {why}", before(&crashed), a.describe()))
                    }
                };
            }
            Err((msg, kind)) => {
                let what = failure_summary(&msg);
                match kind {
                    Failure::Crash => {
                        log.push(record(format!("crashed: {what}")));
                        crashed.push(a.describe());
                    }
                    Failure::OutOfMemory => {
                        log.push(record(format!("out of memory: {what}")));
                        return ChainEnd::Fallback(format!("{}gmsh ran out of memory on the refined mesh ({})", before(&crashed), a.describe()));
                    }
                    Failure::Other => {
                        log.push(record(format!("failed: {what}")));
                        return ChainEnd::Fallback(format!("{}the refined mesh ({}) failed: {what}", before(&crashed), a.describe()));
                    }
                }
            }
        }
    }
    ChainEnd::Fallback(format!("gmsh crashed in all {} attempts ({})", all.len(), crashed.join(", ")))
}

/// The headline of a failed run of the mesher with the line that says why: the last line with a code of the script's own
/// errors (cut before the advice that follows it), else the last line of the log tail.
pub fn failure_summary(msg: &str) -> String {
    let mut lines = msg.lines().map(str::trim).filter(|l| !l.is_empty());
    let head = lines.next().unwrap_or("").trim_end_matches(':').to_string();
    let rest: Vec<&str> = lines.collect();
    match rest.iter().rev().find(|l| l.contains("[IY-F")).or(rest.last()) {
        Some(d) => format!("{head}: {}", d.split("; ").next().unwrap_or(d)),
        None => head,
    }
}

// ---- record ------------------------------------------------------------------------------------------------------------

/// Whether a mesh has the fin-tip edge refinement (written as `applied`, `fallback`, `not_applicable`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TipStatus {
    /// The mesh has it.
    Applied,
    /// Asked for; the mesh is the unrefined one.
    Fallback,
    /// The shape has no fin tip face, or the surface is not a CAD B-rep.
    #[default]
    NotApplicable,
}

impl TipStatus {
    pub fn as_str(self) -> &'static str {
        match self {
            TipStatus::Applied => "applied",
            TipStatus::Fallback => "fallback",
            TipStatus::NotApplicable => "not_applicable",
        }
    }
}

/// Outcome of the fin-tip edge refinement of one mesh (`tip_refinement` of the mesh statistics; RANS meshes only).
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct TipRecord {
    pub status: TipStatus,
    /// Why it was not applied (`fallback`, `not_applicable`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reason: Option<String>,
    /// Edge size of the tip curves in the mesh \[m\] (`None`: the mesh has no refinement).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub size: Option<f64>,
    /// The edge size asked for ([`tip_size`]) \[m\].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub requested_size: Option<f64>,
    /// Fin tip faces of the shape; faces and boundary curves of the meshed domain that got the size (of the refined mesh).
    #[serde(default)]
    pub tip_faces: usize,
    #[serde(default)]
    pub faces_meshed: usize,
    #[serde(default)]
    pub curves: usize,
    /// Every attempt run, in order.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub attempts: Vec<AttemptRecord>,
    /// The quality rule on the refined mesh that came out (accepted or rejected).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rule: Option<RuleMetrics>,
    /// Cells of the refined mesh that came out and of the unrefined mesh, where they are known.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cells_refined: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cells_unrefined: Option<usize>,
}

impl TipRecord {
    pub fn not_applicable(reason: impl Into<String>) -> Self {
        Self { status: TipStatus::NotApplicable, reason: Some(reason.into()), ..Default::default() }
    }

    pub fn applied(&self) -> bool {
        self.status == TipStatus::Applied
    }

    /// One line for the mesh report (`cfd-check --mesh`, the run's notes).
    pub fn summary(&self) -> String {
        let rule = self.rule.as_ref().map_or(String::new(), |r| {
            let sicn = match (r.sicn_min_tips, r.sicn_min_tips_unrefined) {
                (None, _) => "no tetrahedron near the tips".to_string(),
                (Some(t), Some(u)) => format!("smallest SICN near the tips {t:.4} (unrefined mesh {u:.4})"),
                (Some(t), None) => format!("smallest SICN near the tips {t:.4} (at least {RULE_SICN_FLOOR})"),
            };
            format!(
                "; quality rule: 99 % of the size jumps at the layer top within {:.2} (at most {RULE_TOP_RATIO_P99}), {} of {} layer-top faces above 10 ({:.2} %, at most {:.2} %), {sicn}; smallest SICN of the mesh {:.4}",
                r.top_ratio_p99,
                r.top_faces_above_10,
                r.top_faces,
                100.0 * r.top_faces_above_10 as f64 / r.top_faces.max(1) as f64,
                100.0 * RULE_TOP_ABOVE_10_FRACTION,
                r.sicn_min
            )
        });
        match self.status {
            TipStatus::Applied => format!(
                "fin-tip edges: {:.4} mm on {} tip face(s) of the shape ({} face(s) and {} curve(s) of the meshed domain), attempt {} of {}{rule}",
                self.size.unwrap_or(0.0) * 1e3,
                self.tip_faces,
                self.faces_meshed,
                self.curves,
                self.attempts.len(),
                attempts(self.requested_size.unwrap_or(0.0)).len()
            ),
            TipStatus::Fallback => {
                format!("fin-tip edges: not refined, the mesh without the refinement is used ({}){rule}", self.reason.as_deref().unwrap_or(""))
            }
            TipStatus::NotApplicable => format!("fin-tip edges: not applied ({})", self.reason.as_deref().unwrap_or("")),
        }
    }
}

/// The warning of a mesh that falls back to the unrefined mesh (`mach`: the Mach number of the RANS mesh).
pub fn fallback_warning(mach: f64, record: &TipRecord) -> String {
    format!(
        "[IY-F516] RANS mesh of M = {mach}: the fin-tip edge refinement ({:.4} mm on {} tip face(s)) is not used, the mesh is made without it: {}; \
         the normal force of the fins then has the larger discretisation error of the coarser tip edges",
        record.requested_size.unwrap_or(0.0) * 1e3,
        record.tip_faces,
        record.reason.as_deref().unwrap_or("")
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::size_bands::QualityCounts;

    fn face(tag: i64, centroid: [f64; 3], normal: [f64; 3], bbox: [f64; 6], width: f64, planar: bool) -> FaceInfo {
        FaceInfo { tag, kind: "BSpline surface".into(), area: 0.0, centroid, normal, planar, width, bbox, base: false }
    }

    /// The faces of the prepared `basic_finner.step` (full shape, CFD frame) as `step_report.json` lists them: nose cap,
    /// nose, body, per fin the two side faces, the tip face and the leading-edge arc, and the base.
    fn basic_finner_faces() -> Vec<FaceInfo> {
        let mut v = vec![
            face(1, [0.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0, -6e-5, -6e-5, 0.0, 6e-5, 6e-5], 1.198e-4, true),
            face(2, [0.0566, -1e-5, 1e-5], [-0.172, -0.697, 0.697], [0.0, -0.015, -0.015, 0.0852, 0.015, 0.015], 3.074e-2, false),
            face(3, [0.1918, -1e-5, 2e-5], [0.0, -0.707, 0.707], [0.0852, -0.015, -0.015, 0.3, 0.015, 0.015], 4.743e-2, false),
        ];
        // Fin at azimuth phi (0: +y, 90: +z): tip face at r = 45 mm, side faces at r = 30 mm, arc at the leading edge.
        let mut tag = 4;
        for (cy, cz) in [(1.0f64, 0.0f64), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)] {
            let (ty, tz) = (-cz, cy); // the fin plane's normal
            let tip = [0.2891, 0.045 * cy, 0.045 * cz];
            let half = 0.0012;
            let bb = |c: [f64; 3], dx: f64, dr: f64, dt: f64| {
                let (ry, rz) = (dr * cy.abs() + dt * ty.abs(), dr * cz.abs() + dt * tz.abs());
                [c[0] - dx, c[1] - ry, c[2] - rz, c[0] + dx, c[1] + ry, c[2] + rz]
            };
            for s in [-1.0, 1.0] {
                let side = [0.2851, 0.02999 * cy + 0.00066 * s * ty, 0.02999 * cz + 0.00066 * s * tz];
                v.push(face(tag, side, [-0.036, 0.999 * s * ty, 0.999 * s * tz], bb(side, 0.015, 0.015, 0.0012), 1.498e-2, true));
                tag += 1;
            }
            v.push(face(tag, tip, [0.0, cy, cz], bb([0.285, tip[1], tip[2]], 0.015, 0.0, half), 1.261e-3, true));
            tag += 1;
            let arc = [0.27, 0.03 * cy, 0.03 * cz];
            v.push(face(tag, arc, [-1.0, 0.0, 0.0], bb(arc, 5e-5, 0.015, 1.2e-4), 3.643e-4, false));
            tag += 1;
        }
        let mut base = face(tag, [0.3, 0.0, 0.0], [1.0, 0.0, 0.0], [0.3, -0.045, -0.045, 0.3, 0.045, 0.045], 5.947e-3, true);
        base.base = true;
        v.push(base);
        v
    }

    fn basic_finner_fins() -> FinSet {
        FinSet {
            count: 4,
            root_chord: 0.03,
            tip_chord: 0.03,
            span: 0.03,
            sweep: 0.0,
            thickness: 0.0013,
            te_thickness: Some(0.0024),
            x_le_root: 0.27,
            body_radius: 0.015,
            cant_deg: 0.0,
        }
    }

    fn tags(s: &Selection) -> Vec<i64> {
        match s {
            Selection::Faces(f) => f.iter().map(|t| t.tag).collect(),
            _ => Vec::new(),
        }
    }

    #[test]
    fn the_basic_finner_selects_its_four_flat_tip_faces_and_nothing_else() {
        let faces = basic_finner_faces();
        let s = select(&faces, Some(&basic_finner_fins()), 0.0015);
        // One tip face per fin (the third face of each fin block), nothing of the nose, body, side faces, arcs or base.
        assert_eq!(tags(&s), vec![6, 10, 14, 18], "{s:?}");
        if let Selection::Faces(f) = &s {
            for t in f {
                assert!((norm(t.normal) - 1.0).abs() < 1e-12 && (t.point[1].hypot(t.point[2]) - 0.045).abs() < 1e-9);
            }
        }
        // No fins: not applicable, whatever the faces are.
        assert_eq!(select(&faces, None, 0.0015), Selection::NoFins);
        assert_eq!(select(&faces, Some(&FinSet { count: 0, ..basic_finner_fins() }), 0.0015), Selection::NoFins);
    }

    #[test]
    fn the_selection_is_scale_invariant() {
        let fins = basic_finner_fins();
        let base = tags(&select(&basic_finner_faces(), Some(&fins), 0.0015));
        for s in [1e-3, 0.1, 3.0, 25.4, 1000.0] {
            let faces: Vec<FaceInfo> = basic_finner_faces()
                .into_iter()
                .map(|f| FaceInfo { area: f.area * s * s, centroid: f.centroid.map(|v| v * s), bbox: f.bbox.map(|v| v * s), width: f.width * s, ..f })
                .collect();
            let scaled = FinSet {
                root_chord: fins.root_chord * s,
                tip_chord: fins.tip_chord * s,
                span: fins.span * s,
                thickness: fins.thickness * s,
                x_le_root: fins.x_le_root * s,
                body_radius: fins.body_radius * s,
                ..fins.clone()
            };
            let sel = select(&faces, Some(&scaled), 0.0015 * s);
            assert_eq!(tags(&sel), base, "scale {s}");
            // The edge size scales with the wall size: 0.14 mm at 1.5 mm.
            assert!((tip_size(0.0015 * s) / (0.00014 * s) - 1.0).abs() < 1e-8, "scale {s}");
        }
        // The same faces with the wall size alone changed: the width rule (at most 2 wall sizes) cuts them off.
        assert!(matches!(select(&basic_finner_faces(), Some(&fins), 0.0006), Selection::NoTipFace(_)));
    }

    /// The tip face of a plate fin at azimuth `(cy, cz)` whose tip runs from `(x0, r0)` to `(x1, r1)` (x, radius) and is
    /// `w` wide: centre, normal tilted in the x-r plane by the rise of the tip, bounding box.
    fn plate_tip(tag: i64, (cy, cz): (f64, f64), (x0, r0): (f64, f64), (x1, r1): (f64, f64), w: f64) -> FaceInfo {
        let (dx, dr) = (x1 - x0, r1 - r0);
        let l = dx.hypot(dr);
        let (nx, nr) = (-dr / l, dx / l);
        let (rm, xm) = (0.5 * (r0 + r1), 0.5 * (x0 + x1));
        let (ty, tz) = (-cz, cy);
        let (rlo, rhi) = (r0.min(r1), r0.max(r1));
        let ys = [rlo * cy - 0.5 * w * ty.abs(), rhi * cy + 0.5 * w * ty.abs()];
        let zs = [rlo * cz - 0.5 * w * tz.abs(), rhi * cz + 0.5 * w * tz.abs()];
        let bbox = [x0, ys[0].min(ys[1]), zs[0].min(zs[1]), x1, ys[0].max(ys[1]), zs[0].max(zs[1])];
        face(tag, [xm, rm * cy, rm * cz], [nx, nr * cy, nr * cz], bbox, w, true)
    }

    const AZIMUTHS: [(f64, f64); 4] = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)];

    /// Plate fins 30 mm in chord and span on a 15 mm body, the tip of each fin given by `tip`.
    fn plate_fins(tip: impl Fn(i64, (f64, f64)) -> Vec<FaceInfo>) -> (Vec<FaceInfo>, FinSet) {
        let faces = AZIMUTHS.iter().enumerate().flat_map(|(k, &a)| tip(10 * k as i64 + 1, a)).collect();
        (faces, FinSet { thickness: 0.0012, te_thickness: None, ..basic_finner_fins() })
    }

    #[test]
    fn blunt_pointed_and_rounded_tips_and_cones_are_not_refined_and_the_note_says_what_was_found() {
        let fins = basic_finner_fins();
        // Blunt tips: the tip faces 8 mm wide against a 1.5 mm wall.
        let blunt: Vec<FaceInfo> = basic_finner_faces().into_iter().map(|f| if f.width == 1.261e-3 { FaceInfo { width: 0.008, ..f } } else { f }).collect();
        match select(&blunt, Some(&fins), 0.0015) {
            Selection::NoTipFace(why) => assert!(why.contains("4 face(s) wider than 2 wall_size") && !why.contains("shorter"), "{why}"),
            s => panic!("{s:?}"),
        }
        // Pointed tips (tip chord 0 at the trailing edge, sweep 30 mm): the faces at the tip are short slivers.
        let pointed: Vec<FaceInfo> = basic_finner_faces()
            .into_iter()
            .map(|f| if f.width == 1.261e-3 { FaceInfo { bbox: [0.2999, f.bbox[1], f.bbox[2], 0.3, f.bbox[4], f.bbox[5]], ..f } } else { f })
            .collect();
        match select(&pointed, Some(&FinSet { tip_chord: 0.0, sweep: 0.03, ..fins.clone() }), 0.0015) {
            Selection::NoTipFace(why) => assert!(why.contains("4 face(s) shorter along the axis"), "{why}"),
            s => panic!("{s:?}"),
        }
        // Rounded tips: the tip faces are not planar; nothing planar is at the tips.
        let rounded: Vec<FaceInfo> = basic_finner_faces().into_iter().map(|f| if f.width == 1.261e-3 { FaceInfo { planar: false, ..f } } else { f }).collect();
        match select(&rounded, Some(&fins), 0.0015) {
            Selection::NoTipFace(why) => assert!(why.contains("no planar face") && why.contains("pointed or rounded"), "{why}"),
            s => panic!("{s:?}"),
        }
        // A cone (nose and base only) has no fins.
        let cone = vec![basic_finner_faces()[1].clone(), basic_finner_faces().last().unwrap().clone()];
        assert_eq!(select(&cone, None, 0.0015), Selection::NoFins);
    }

    #[test]
    fn a_tip_that_rises_along_the_chord_is_a_tip_face_up_to_10_degrees_and_named_as_tilted_beyond() {
        // The tip of the plate fins runs from r 45 - d/2 at the leading edge to r 45 + d/2 at the trailing edge; the extracted
        // fin set has its tip at the largest radius (the faces of the reviewer's CADs slant3, slant7, slant12).
        for (d, deg, selected) in [(0.0016, 3.05, true), (0.004, 7.59, true), (0.0064, 12.04, false)] {
            let (faces, fins) = plate_fins(|t, a| vec![plate_tip(t, a, (0.27, 0.045 - 0.5 * d), (0.3, 0.045 + 0.5 * d), 0.0012)]);
            let fins = FinSet { span: 0.03 + 0.5 * d, ..fins };
            let n = &faces[0].normal;
            let tilt = n[1].hypot(n[2]).acos().to_degrees();
            assert!((tilt - deg).abs() < 0.01, "{tilt}");
            match (select(&faces, Some(&fins), 0.0015), selected) {
                (Selection::Faces(f), true) => assert_eq!(f.len(), 4),
                (Selection::NoTipFace(why), false) => {
                    assert!(why.contains("4 planar face(s) tilted more than 10 degrees") && !why.contains("pointed or rounded"), "{why}")
                }
                (s, _) => panic!("{deg} deg: {s:?}"),
            }
        }
        // Radial but below the tip radius (a step 3 mm below the tip): named as such.
        let (faces, fins) = plate_fins(|t, a| vec![plate_tip(t, a, (0.27, 0.042), (0.3, 0.042), 0.0012)]);
        match select(&faces, Some(&fins), 0.0015) {
            Selection::NoTipFace(why) => assert!(why.contains("4 radial planar face(s) that do not reach the tip radius"), "{why}"),
            s => panic!("{s:?}"),
        }
        // A flat leading edge of a delta fin swept by 81.5 degrees faces radially within 10 degrees and reaches the tip radius,
        // but from the root: not a tip face, and not one of the faces at the tips the note speaks of.
        let (faces, fins) = plate_fins(|t, a| vec![plate_tip(t, a, (0.1, 0.015), (0.3, 0.045), 0.0012)]);
        let delta = FinSet { x_le_root: 0.1, sweep: 0.2, tip_chord: 0.0, root_chord: 0.2, ..fins };
        match select(&faces, Some(&delta), 0.0015) {
            Selection::NoTipFace(why) => assert!(why.contains("no planar face"), "{why}"),
            s => panic!("{s:?}"),
        }
    }

    #[test]
    fn a_tip_face_split_into_patches_is_judged_and_selected_as_one() {
        // The reviewer's split6040: each tip face in two coplanar patches, 18 mm and 12 mm long (half the tip chord is 15 mm).
        let (faces, fins) =
            plate_fins(|t, a| vec![plate_tip(t, a, (0.27, 0.045), (0.288, 0.045), 0.0012), plate_tip(t + 1, a, (0.288, 0.045), (0.3, 0.045), 0.0012)]);
        match select(&faces, Some(&fins), 0.0015) {
            Selection::Faces(f) => assert_eq!(f.iter().map(|t| t.tag).collect::<Vec<_>>(), [1, 2, 11, 12, 21, 22, 31, 32]),
            s => panic!("{s:?}"),
        }
        // Two patches 10 mm apart are separate faces: each is short.
        let (faces, fins) =
            plate_fins(|t, a| vec![plate_tip(t, a, (0.27, 0.045), (0.28, 0.045), 0.0012), plate_tip(t + 1, a, (0.29, 0.045), (0.3, 0.045), 0.0012)]);
        match select(&faces, Some(&fins), 0.0015) {
            Selection::NoTipFace(why) => assert!(why.contains("8 face(s) shorter along the axis"), "{why}"),
            s => panic!("{s:?}"),
        }
        // Patches of different fins are never one group (the planes differ, opposite fins are 90 mm apart).
        assert!(!same_tip_face(
            &TipFace { tag: 1, normal: [0.0, 1.0, 0.0], point: [0.28, 0.045, 0.0], bbox: [0.27, 0.045, -6e-4, 0.3, 0.045, 6e-4], width: 1e-3 },
            &TipFace { tag: 2, normal: [0.0, -1.0, 0.0], point: [0.28, -0.045, 0.0], bbox: [0.27, -0.045, -6e-4, 0.3, -0.045, 6e-4], width: 1e-3 },
            3e-4
        ));
    }

    #[test]
    fn a_rail_guide_as_high_as_the_fins_is_not_a_tip_face() {
        // The reviewer's rail: guides 20 mm long at x 150..170 mm with their top at r 45 mm, between the fins.
        let r = std::f64::consts::FRAC_1_SQRT_2;
        let (mut faces, fins) = plate_fins(|t, a| vec![plate_tip(t, a, (0.27, 0.045), (0.3, 0.045), 0.0012)]);
        for (k, a) in [(r, r), (-r, r), (-r, -r), (r, -r)].into_iter().enumerate() {
            faces.push(plate_tip(100 + k as i64, a, (0.15, 0.045), (0.17, 0.045), 0.0016));
        }
        assert_eq!(tags(&select(&faces, Some(&fins), 0.0015)), [1, 11, 21, 31]);
        // Without the fin tips the guides alone give the note of nothing at the tips.
        match select(&faces[4..], Some(&fins), 0.0015) {
            Selection::NoTipFace(why) => assert!(why.contains("no planar face"), "{why}"),
            s => panic!("{s:?}"),
        }
    }

    #[test]
    fn the_edge_size_is_0_14_mm_on_the_basic_finner_and_follows_the_level() {
        assert_eq!(tip_size(0.0015), 0.00014);
        assert_eq!(tip_size(0.0015), (0.14f64 * 1e-3 * 1e9).round() / 1e9, "the value of the study");
        // size_factor 0.794: the level wall size; 9 significant digits.
        let h = tip_size(0.794 * 0.0015);
        assert!((h / (0.794 * 0.00014) - 1.0).abs() < 1e-8 && h == round_sig(h));
        // The perturbed sizes of the attempts are 1e-6 and 2e-6 larger, at 9 digits.
        let a = attempts(0.00014);
        assert_eq!(a.len(), 4);
        assert_eq!((a[0].size, a[0].algorithm3d), (0.00014, 10));
        assert_eq!((a[1].size, a[1].algorithm3d), (1.4000014e-4, 10));
        assert_eq!((a[2].size, a[2].algorithm3d), (1.4000028e-4, 10));
        assert_eq!((a[3].size, a[3].algorithm3d), (0.00014, 1));
    }

    fn stats(p99: f64, top: usize, above: usize) -> MeshStats {
        MeshStats {
            cells: 1000,
            bl_top_ratio_p99: p99,
            quality_counts: Some(QualityCounts { tets: 10, sicn_min: 0.0049, bl_top_faces: top, bl_top_faces_above_10: above, ..Default::default() }),
            ..Default::default()
        }
    }

    #[test]
    fn the_quality_rule_at_its_thresholds() {
        let tips = |s: f64| (s, 140_000usize);
        let pass = |s: &MeshStats, t: (f64, usize), u: Option<f64>| judge(s, t, u).1 == Verdict::Pass;
        // The 0.14 mm mesh of the Basic Finner at M 2.375: p99 7.10, 45 of 36 746 faces above 10, SICN near the tips 0.024 (the
        // smallest of the whole mesh, 0.0049 here, is not part of the rule).
        assert!(pass(&stats(7.10, 36_746, 45), tips(0.024), None));
        // p99 at and just above 20.28.
        assert!(pass(&stats(20.28, 36_746, 45), tips(0.024), None));
        assert!(matches!(judge(&stats(20.29, 36_746, 45), tips(0.024), None).1, Verdict::Fail(w) if w.contains("20.29")));
        assert!(matches!(judge(&stats(f64::NAN, 36_746, 45), tips(0.024), None).1, Verdict::Fail(_)));
        // 1.65 % of the layer-top faces: 165 of 10 000 pass, 166 do not.
        assert!(pass(&stats(5.0, 10_000, 165), tips(0.024), None));
        assert!(matches!(judge(&stats(5.0, 10_000, 166), tips(0.024), None).1, Verdict::Fail(w) if w.contains("166 of 10000")));
        // The faces of the mesh the rule was fixed on: 1 304 of 79 329 pass.
        assert!(pass(&stats(5.0, 79_329, 1304), tips(0.024), None));
        // SICN near the tips: the floor 0.018 (the lowest of the unrefined meshes near the tips) passes; below it the unrefined
        // mesh decides, also for 0.007 (above the smallest SICN of a whole mesh, but below the floor near the tips).
        assert_eq!(RULE_SICN_FLOOR, 0.018);
        assert!(pass(&stats(5.0, 10_000, 10), tips(RULE_SICN_FLOOR), None));
        assert!(pass(&stats(5.0, 10_000, 10), tips(0.026), None), "the lowest of the eight product meshes");
        assert_eq!(judge(&stats(5.0, 10_000, 10), tips(0.0179), None).1, Verdict::NeedsUnrefined);
        assert_eq!(judge(&stats(5.0, 10_000, 10), tips(0.007), None).1, Verdict::NeedsUnrefined);
        assert!(matches!(judge(&stats(5.0, 10_000, 10), tips(0.007), Some(0.0184)).1, Verdict::Fail(w) if w.contains("0.00700") && w.contains("0.01840")));
        assert!(pass(&stats(5.0, 10_000, 10), tips(0.007), Some(0.0065)));
        assert!(pass(&stats(5.0, 10_000, 10), tips(0.0005), Some(0.0005)));
        // The 0.07 mm meshes of the study (0.0108 and 0.0133 near the tips) go to the comparison and fail against their
        // unrefined meshes (0.065 near the tips at M 2.375).
        for t in [0.01077, 0.01334] {
            assert!(matches!(judge(&stats(5.0, 10_000, 10), tips(t), Some(0.06516)).1, Verdict::Fail(w) if w.contains("near the fin tips")));
        }
        // A comparison value that is not a number (the unrefined mesh has no tetrahedron there) is no comparison.
        assert_eq!(judge(&stats(5.0, 10_000, 10), tips(0.007), Some(f64::INFINITY)).1, Verdict::NeedsUnrefined);
        // A failing p99 or count does not ask for the unrefined mesh; no tetrahedron near the tips fails.
        assert!(matches!(judge(&stats(25.0, 10_000, 10), tips(0.001), None).1, Verdict::Fail(_)));
        assert!(matches!(judge(&stats(5.0, 10_000, 10), (f64::INFINITY, 0), None).1, Verdict::Fail(w) if w.contains("no tetrahedron")));
        // Without quality counts or without a layer top the rule fails.
        let none = MeshStats { quality_counts: None, analysis_error: Some("bad file".into()), ..stats(5.0, 1, 0) };
        assert!(matches!(judge(&none, tips(0.1), None), (None, Verdict::Fail(w)) if w.contains("bad file")));
        assert!(matches!(judge(&stats(1.0, 0, 0), tips(0.5), None).1, Verdict::Fail(w) if w.contains("no faces at the layer top")));
        // The metrics are recorded with the verdict, the smallest SICN of the whole mesh as information.
        let (m, _) = judge(&stats(7.1, 36_746, 45), (0.024, 140_375), Some(0.065));
        let want = RuleMetrics {
            top_ratio_p99: 7.1,
            top_faces: 36_746,
            top_faces_above_10: 45,
            sicn_min_tips: Some(0.024),
            tets_near_tips: 140_375,
            sicn_min_tips_unrefined: Some(0.065),
            sicn_min: 0.0049,
        };
        assert_eq!(m.unwrap(), want);
    }

    #[test]
    fn the_zone_of_the_sicn_criterion_reaches_over_the_layer_and_the_grading_and_not_to_the_fin_roots() {
        // The Basic Finner at M 2.375: layer 5.28 mm, wall 1.5 mm, tip 0.14 mm, growth 1.2, top size 0.936 mm: 14.0 mm round
        // the +y tip face (r = 45 mm), so the zone starts at r = 31.0 mm, clear of the fin roots at r = 15 to 18 mm.
        let face = TipFace { tag: 5, normal: [0.0, 1.0, 0.0], point: [0.289, 0.045, 0.0], bbox: [0.27, 0.045, -0.0012, 0.3, 0.045, 0.0012], width: 1.26e-3 };
        let z = zone_boxes(&request(vec![face], 0.0015), 0.00528, 0.0015, 1.2, 0.000936);
        let m: f64 = 0.00528 + (0.0015 - 0.00014) / 0.2 + 2.0 * 0.000936;
        assert!((m - 0.013952).abs() < 1e-9);
        assert!((z[0][1] - (0.045 - m)).abs() < 1e-12 && (z[0][4] - (0.045 + m)).abs() < 1e-12 && (z[0][0] - (0.27 - m)).abs() < 1e-12);
        assert!(z[0][1] > 0.018, "the fin roots are outside");
        // It scales with the shape.
        let face10 = TipFace { tag: 5, normal: [0.0, 1.0, 0.0], point: [2.89, 0.45, 0.0], bbox: [2.7, 0.45, -0.012, 3.0, 0.45, 0.012], width: 1.26e-2 };
        let big = zone_boxes(&request(vec![face10], 0.015), 0.0528, 0.015, 1.2, 0.00936);
        assert!((big[0][1] - 10.0 * z[0][1]).abs() < 1e-9);
        // The rule enters the hash of a request.
        assert!(
            rule_key().contains("20.28")
                && rule_key().contains("0.0165")
                && rule_key().contains("0.018")
                && rule_key().contains("Delaunay")
                && !rule_key().contains("classifier")
        );
    }

    /// A mocked mesher: the outcome of each attempt in order (an error is classified with an empty log).
    fn chain(outcomes: &[Result<f64, &str>], rule: impl Fn(f64) -> Result<(), String>) -> (ChainEnd<f64>, Vec<AttemptRecord>, usize) {
        let mut log = Vec::new();
        let mut calls = 0;
        let end = run_chain(
            0.00014,
            |_a| {
                calls += 1;
                outcomes[calls - 1].map_err(|e| (e.to_string(), classify_failure(e, "")))
            },
            |m| rule(*m),
            &mut log,
        );
        (end, log, calls)
    }

    #[test]
    fn the_fallback_chain_retries_crashes_and_falls_back_on_the_rule_memory_and_other_errors() {
        let abort = "[IY-F011] RANS mesh of M = 3.147: gmsh meshing of the CAD surface failed (killed by signal 6) (log: m.log):\ncorrupted size vs. prev_size";
        let ok = |_: f64| Ok(());
        // Abort, abort, mesh: the third attempt (size + 2e-6) is accepted.
        let (end, log, calls) = chain(&[Err(abort), Err(abort), Ok(1.0)], ok);
        assert_eq!(calls, 3);
        match end {
            ChainEnd::Accepted { attempt, mesh } => assert!(attempt.size == 1.4000028e-4 && attempt.algorithm3d == 10 && mesh == 1.0),
            e => panic!("{e:?}"),
        }
        assert_eq!(log.iter().map(|r| r.outcome.split(':').next().unwrap()).collect::<Vec<_>>(), ["crashed", "crashed", "accepted"]);
        // The first mesh decides: a rule failure falls back at once, without further attempts.
        let (end, log, calls) = chain(&[Ok(9.0)], |_| Err("99 % of the size jumps ... more than 20.28".into()));
        assert_eq!(calls, 1);
        assert!(matches!(end, ChainEnd::Fallback(r) if r.contains("fails the quality rule") && r.contains("20.28")));
        assert!(log[0].outcome.starts_with("rejected: "));
        // Four crashes: the Delaunay attempt last, then the fallback naming all of them.
        let tet = "gmsh meshing failed (log: m.log):\n[IY-F036] mesh error: the tetrahedral mesh outside the boundary layer failed";
        let (end, log, calls) = chain(&[Err(abort), Err(abort), Err(tet), Err(abort)], ok);
        assert_eq!(calls, 4);
        assert_eq!(log.last().unwrap().algorithm3d, 1);
        assert!(matches!(end, ChainEnd::Fallback(r) if r.starts_with("gmsh crashed in all 4 attempts") && r.contains("Delaunay")));
        // Out of memory or another error: no further attempts.
        let oom =
            "[IY-F011] gmsh meshing failed (killed by signal 9 (most likely out of memory: close other programs or use a larger wall_size)) (log: m.log):";
        let (end, _, calls) = chain(&[Err(oom), Ok(1.0)], ok);
        assert!(calls == 1 && matches!(end, ChainEnd::Fallback(r) if r.contains("out of memory")));
        let layer = "gmsh meshing failed (log: m.log):\n[IY-F038] mesh error: the prismatic boundary layer is invalid";
        assert_eq!(classify_failure(layer, ""), Failure::Other);
        let (end, _, calls) = chain(&[Err(layer), Ok(1.0)], ok);
        assert!(calls == 1 && matches!(end, ChainEnd::Fallback(r) if r.contains("failed")));
        // Crashes before another failure are named in its reason, with the line of the log that says why.
        let (end, log, calls) = chain(&[Err(abort), Err(abort), Err(abort), Err(layer)], ok);
        assert_eq!(calls, 4);
        match end {
            ChainEnd::Fallback(r) => {
                assert!(
                    r.starts_with(
                        "gmsh crashed with HXT with 1.40000000e-4 m, HXT with 1.40000140e-4 m, HXT with 1.40000280e-4 m; then the refined mesh (Delaunay"
                    ),
                    "{r}"
                );
                assert!(r.ends_with("[IY-F038] mesh error: the prismatic boundary layer is invalid"), "{r}");
            }
            e => panic!("{e:?}"),
        }
        assert!(log[0].outcome.ends_with("(log: m.log): corrupted size vs. prev_size"), "{}", log[0].outcome);
        let advice = "gmsh meshing failed (log: m.log):\nInfo : x\n[IY-F038] mesh error: 245 inverted prisms; use model = \"euler\"";
        assert_eq!(failure_summary(advice), "gmsh meshing failed (log: m.log): [IY-F038] mesh error: 245 inverted prisms");
        assert_eq!(failure_summary("[IY-F010] failed (log: x)"), "[IY-F010] failed (log: x)");
        assert_eq!(classify_failure(abort, ""), Failure::Crash);
        assert_eq!(classify_failure(tet, ""), Failure::Crash);
        // A failure without a code is a crash only without a Python traceback: an error in the scripts is not retried.
        let uncoded = "[IY-F010] gmsh meshing failed (log: x):\nInfo : Meshing 3D...";
        assert_eq!(classify_failure(uncoded, "Info : Meshing 3D...\n"), Failure::Crash);
        let traceback = "Traceback (most recent call last):\n  File \"tip_edges.py\", line 40, in match\nKeyError: 'point'\n";
        assert_eq!(classify_failure(uncoded, traceback), Failure::Other);
        assert_eq!(classify_failure(&format!("[IY-F010] gmsh meshing failed (log: x):\n{traceback}"), ""), Failure::Other);
        let (end, log, calls) = chain(&[Err("[IY-F010] failed (log: x):\nTraceback (most recent call last):\nKeyError: 'point'"), Ok(1.0)], ok);
        assert!(calls == 1 && log[0].outcome.starts_with("failed: ") && matches!(end, ChainEnd::Fallback(r) if r.contains("KeyError")), "{log:?}");
    }

    #[test]
    fn the_script_patch_is_one_insertion_into_the_layer_branch() {
        let base = crate::step_mesh::SCRIPT;
        assert_eq!(base.matches(ANCHOR).count(), 1, "the anchor of the tip field must occur once in mesh_step.py");
        let s = mesh_script(base);
        assert_ne!(s, base);
        // Only lines are added: removing them gives the script back.
        let added = ["    import tip_edges\n\n", "    tip_edges.apply(p, wall, face_plane)\n", "    tip_edges.restore()\n"];
        let mut back = s.clone();
        for a in added {
            assert_eq!(back.matches(a).count(), 1, "{a}");
            back = back.replacen(a, "", 1);
        }
        assert_eq!(back, base);
        // The tip field comes after the size field and before the surface mesh; it is gone before the prism layer.
        let (f, a, m, r, b) = (
            s.find("size_field(wall + cap)\n    import").unwrap(),
            s.find("tip_edges.apply").unwrap(),
            s.find("    surface_mesh()\n    tip_edges").unwrap(),
            s.find("tip_edges.restore").unwrap(),
            s.find("bl_layer.build(").unwrap(),
        );
        assert!(f < a && a < m && m < r && r < b);
        // The module reads what the parameters give it.
        for k in ["p[\"tip_refine\"]", "tr[\"size\"]", "tr[\"sampling\"]", "s[\"normal\"]", "s[\"point\"]", "s[\"bbox\"]", "p[\"min_size\"]", "p[\"growth\"]"] {
            assert!(SCRIPT.contains(k), "{k}");
        }
        let j = serde_json::to_value(request(vec![TipFace { tag: 1, normal: [0.0, 1.0, 0.0], point: [0.0; 3], bbox: [0.0; 6], width: 1e-3 }], 0.0015)).unwrap();
        for k in ["size", "sampling", "faces"] {
            assert!(j.get(k).is_some(), "{k}");
        }
        assert!(j["faces"][0].get("normal").is_some() && j["faces"][0].get("bbox").is_some() && j["faces"][0].get("point").is_some());
    }

    #[test]
    fn records_say_what_happened() {
        let na = TipRecord::not_applicable("the rocket has no fins");
        assert!(!na.applied() && na.summary().contains("not applied (the rocket has no fins)"));
        let j = serde_json::to_value(&na).unwrap();
        assert_eq!(j["status"], "not_applicable");
        assert!(j.get("size").is_none() && j.get("attempts").is_none() && j.get("rule").is_none());
        let fb = TipRecord {
            status: TipStatus::Fallback,
            reason: Some("gmsh crashed in all 4 attempts".into()),
            requested_size: Some(0.00014),
            tip_faces: 4,
            ..Default::default()
        };
        let w = fallback_warning(3.147, &fb);
        assert!(w.starts_with("[IY-F516] RANS mesh of M = 3.147:") && w.contains("0.1400 mm on 4 tip face(s)") && w.contains("gmsh crashed in all 4"), "{w}");
        let ap = TipRecord {
            status: TipStatus::Applied,
            reason: None,
            size: Some(0.00014),
            requested_size: Some(0.00014),
            tip_faces: 4,
            faces_meshed: 3,
            curves: 12,
            attempts: vec![AttemptRecord { size: 0.00014, algorithm3d: 10, outcome: "accepted".into() }],
            rule: Some(RuleMetrics {
                top_ratio_p99: 7.1,
                top_faces: 36_746,
                top_faces_above_10: 45,
                sicn_min_tips: Some(0.024),
                tets_near_tips: 140_375,
                sicn_min_tips_unrefined: None,
                sicn_min: 0.0064,
            }),
            cells_refined: Some(2_224_769),
            cells_unrefined: None,
        };
        let s = ap.summary();
        assert!(
            s.contains("0.1400 mm on 4 tip face(s)") && s.contains("3 face(s) and 12 curve(s)") && s.contains("attempt 1 of 4") && s.contains("45 of 36746"),
            "{s}"
        );
        let back: TipRecord = serde_json::from_value(serde_json::to_value(&ap).unwrap()).unwrap();
        assert_eq!(back, ap);
        // The status is written as the names of the record.
        for (st, name) in [(TipStatus::Applied, "applied"), (TipStatus::Fallback, "fallback"), (TipStatus::NotApplicable, "not_applicable")] {
            assert_eq!(serde_json::to_value(st).unwrap(), serde_json::json!(name));
            assert_eq!(st.as_str(), name);
        }
        // A fallback for "no tetrahedron near the tips" is read back from its text (it is remembered in a file).
        let stats = MeshStats {
            bl_top_ratio_p99: 5.0,
            quality_counts: Some(QualityCounts { tets: 10, sicn_min: 0.3, bl_top_faces: 100, ..Default::default() }),
            ..Default::default()
        };
        let (metrics, verdict) = judge(&stats, (f64::INFINITY, 0), None);
        assert!(matches!(verdict, Verdict::Fail(ref w) if w.contains("no tetrahedron")));
        let none = TipRecord { status: TipStatus::Fallback, reason: Some("no tetrahedron lies near the fin tips".into()), rule: metrics, ..Default::default() };
        let text = serde_json::to_string(&none).unwrap();
        assert!(!text.contains("inf") && !text.contains("NaN"), "{text}");
        let back: TipRecord = serde_json::from_str(&text).unwrap();
        assert_eq!(back, none);
        assert_eq!(back.rule.unwrap().sicn_min_tips, None);
        assert!(none.summary().contains("no tetrahedron near the tips"), "{}", none.summary());
    }
}
