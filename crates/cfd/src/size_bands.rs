// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Cell size of a volume mesh by distance from the wall: how fine the mesh really is in space.
//!
//! `aero.cfd.size_factor` scales the target lengths of the mesh, but the mesher decides the cells. These statistics
//! measure the result: the cells of the finished SU2 mesh are put into bands of the distance of the cell centre from
//! the wall (the `wall` and `base` markers), and each band reports its cell count and the median and the 90th percentile of
//! the cell length `volume^(1/3)`. For two levels of a family the ratio of the medians in a band is the refinement achieved
//! there, to be compared with the ratio of the factors.
//!
//! # Bands
//!
//! Edges in metres: the thickness `T` of the prism layer (RANS), then `0.01 L`, `0.1 L` and `L` for the body length `L`,
//! each only where it lies beyond the edge before it (on the Basic Finner `T` is thicker than `0.01 L`, so that band is
//! missing). The bands are `(0, T]` (`layer`), `(T, 0.01 L]`, `(0.01 L, 0.1 L]`, `(0.1 L, L]` and everything beyond `L`
//! up to the far field. A prism cell is in the layer by construction; every other cell is classified by the distance of its
//! centre from the wall. The wall is sampled at a spacing of `0.001 L` (the same on every level, so the bands are the
//! same region of space on every level, with an error of at most that spacing).
//!
//! The mesh is read from the SU2 file, so the statistics are the same for every surface mode and for the half, mirrored
//! and full domains, and need no mesher.

use anyhow::{bail, Context, Result};
use serde::{Deserialize, Serialize};
use std::io::BufRead;
use std::path::Path;

/// Spacing of the wall samples in body lengths.
const SAMPLE_SPACING: f64 = 1e-3;
/// Upper limit of the number of wall samples (the spacing grows where the wall mesh is coarse).
const MAX_SAMPLES: usize = 4_000_000;

/// Cells of one band of the distance from the wall.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SizeBand {
    /// `0..T` (the prism layer), `T..0.01L`, `0.01L..0.1L`, `0.1L..L`, `L..R` (beyond `L` up to the far field).
    pub name: String,
    /// Inner edge \[m\] (0 for the first band) and outer edge \[m\] (`None`: the far field).
    pub from_m: f64,
    pub to_m: Option<f64>,
    pub cells: usize,
    /// Median and 90th percentile of the cell length `volume^(1/3)` \[m\] (`None` without cells).
    pub median_m: Option<f64>,
    pub p90_m: Option<f64>,
}

/// SU2 element types (VTK numbering).
const TET: u32 = 10;
const HEX: u32 = 12;
const PRISM: u32 = 13;
const PYRAMID: u32 = 14;

type P3 = [f64; 3];

fn sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn norm(a: P3) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}

fn cross(a: P3, b: P3) -> P3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn tet_volume(a: P3, b: P3, c: P3, d: P3) -> f64 {
    let (u, v, w) = (sub(b, a), sub(c, a), sub(d, a));
    ((u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0]) + u[2] * (v[0] * w[1] - v[1] * w[0])) / 6.0).abs()
}

/// Volume of a cell from its corner points (`None` for an element type that is not a volume cell). A prism is cut into
/// three tetrahedra, a pyramid into two and a hexahedron into five; the volume is exact for plane faces.
fn cell_volume(kind: u32, p: &[P3]) -> Option<f64> {
    let t = |i: usize, j: usize, k: usize, l: usize| tet_volume(p[i], p[j], p[k], p[l]);
    Some(match (kind, p.len()) {
        (TET, 4) => t(0, 1, 2, 3),
        (PRISM, 6) => t(0, 1, 2, 3) + t(1, 2, 3, 4) + t(2, 3, 4, 5),
        (PYRAMID, 5) => t(0, 1, 2, 4) + t(0, 2, 3, 4),
        (HEX, 8) => t(0, 1, 3, 4) + t(1, 2, 3, 6) + t(1, 4, 5, 6) + t(3, 4, 6, 7) + t(1, 3, 4, 6),
        _ => return None,
    })
}

fn nodes_per_cell(kind: u32) -> Option<usize> {
    match kind {
        TET => Some(4),
        PRISM => Some(6),
        PYRAMID => Some(5),
        HEX => Some(8),
        _ => None,
    }
}

/// The volume cells and the wall points of an SU2 mesh.
struct Su2 {
    nodes: Vec<P3>,
    /// Element type and the offset of its node indices in `corner`.
    kind: Vec<u32>,
    corner: Vec<u32>,
    /// Triangles of the markers `wall` and `base`.
    wall: Vec<[u32; 3]>,
}

fn read_su2(path: &Path) -> Result<Su2> {
    let f = std::fs::File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    let mut lines = std::io::BufReader::with_capacity(1 << 20, f);
    let mut line = String::new();
    let mut m = Su2 { nodes: Vec::new(), kind: Vec::new(), corner: Vec::new(), wall: Vec::new() };
    let count = |l: &str| l.split('=').nth(1).and_then(|v| v.split_whitespace().next()).and_then(|v| v.parse::<usize>().ok());
    let mut next = |line: &mut String| -> Result<bool> {
        line.clear();
        Ok(lines.read_line(line)? > 0)
    };
    let mut tag = String::new();
    while next(&mut line)? {
        if line.starts_with("NELEM=") {
            let n = count(&line).context("bad NELEM")?;
            m.kind.reserve(n);
            for _ in 0..n {
                if !next(&mut line)? {
                    bail!("truncated element list");
                }
                let mut it = line.split_ascii_whitespace();
                let kind: u32 = it.next().and_then(|v| v.parse().ok()).context("bad element line")?;
                let k = nodes_per_cell(kind).with_context(|| format!("unsupported element type {kind}"))?;
                let before = m.corner.len();
                m.corner.extend(it.take(k).filter_map(|v| v.parse::<u32>().ok()));
                if m.corner.len() - before != k {
                    bail!("bad element line: {}", line.trim());
                }
                m.kind.push(kind);
            }
        } else if line.starts_with("NPOIN=") {
            let n = count(&line).context("bad NPOIN")?;
            m.nodes.reserve(n);
            for _ in 0..n {
                if !next(&mut line)? {
                    bail!("truncated node list");
                }
                let mut it = line.split_ascii_whitespace().map(|v| v.parse::<f64>());
                match (it.next(), it.next(), it.next()) {
                    (Some(Ok(x)), Some(Ok(y)), Some(Ok(z))) => m.nodes.push([x, y, z]),
                    _ => bail!("bad node line: {}", line.trim()),
                }
            }
        } else if let Some(t) = line.strip_prefix("MARKER_TAG=") {
            tag = t.trim().to_string();
        } else if line.starts_with("MARKER_ELEMS=") {
            let n = count(&line).context("bad MARKER_ELEMS")?;
            let wanted = tag == "wall" || tag == "base";
            for _ in 0..n {
                if !next(&mut line)? {
                    bail!("truncated marker");
                }
                if wanted {
                    let v: Vec<u32> = line.split_ascii_whitespace().filter_map(|s| s.parse().ok()).collect();
                    // Triangle (5); a quadrilateral (9) is split into two triangles.
                    match v.first() {
                        Some(5) if v.len() >= 4 => m.wall.push([v[1], v[2], v[3]]),
                        Some(9) if v.len() >= 5 => {
                            m.wall.push([v[1], v[2], v[3]]);
                            m.wall.push([v[1], v[3], v[4]]);
                        }
                        _ => {}
                    }
                }
            }
        }
    }
    if m.nodes.is_empty() || m.kind.is_empty() {
        bail!("{} has no nodes or no volume cells", path.display());
    }
    let n = m.nodes.len() as u32;
    if m.corner.iter().any(|&i| i >= n) || m.wall.iter().flatten().any(|&i| i >= n) {
        bail!("{} refers to a node that does not exist", path.display());
    }
    Ok(m)
}

/// Points on the wall triangles on a lattice of about `spacing` (at most `MAX_SAMPLES` points: the spacing grows where
/// the triangles are coarse).
fn wall_samples(nodes: &[P3], wall: &[[u32; 3]], spacing: f64) -> Vec<P3> {
    let edge = |t: &[u32; 3]| {
        let d = |a: usize, b: usize| {
            let v = sub(nodes[t[a] as usize], nodes[t[b] as usize]);
            (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
        };
        d(0, 1).max(d(1, 2)).max(d(2, 0))
    };
    let divisions = |t: &[u32; 3], s: f64| ((edge(t) / s).ceil() as usize).max(1);
    let total = |s: f64| wall.iter().map(|t| (divisions(t, s) + 1) * (divisions(t, s) + 2) / 2).sum::<usize>();
    let mut s = spacing;
    for _ in 0..8 {
        let n = total(s);
        if n <= MAX_SAMPLES {
            break;
        }
        s *= (n as f64 / MAX_SAMPLES as f64).sqrt();
    }
    let mut out = Vec::with_capacity(total(s).min(MAX_SAMPLES + MAX_SAMPLES / 4));
    for t in wall {
        let (a, b, c) = (nodes[t[0] as usize], nodes[t[1] as usize], nodes[t[2] as usize]);
        let n = divisions(t, s);
        for i in 0..=n {
            for j in 0..=(n - i) {
                let (u, v) = (i as f64 / n as f64, j as f64 / n as f64);
                let w = 1.0 - u - v;
                out.push([a[0] * w + b[0] * u + c[0] * v, a[1] * w + b[1] * u + c[1] * v, a[2] * w + b[2] * u + c[2] * v]);
            }
        }
    }
    out
}

/// A balanced k-d tree stored in place: the median of every slice is its node, the halves are its subtrees.
struct KdTree(Vec<P3>);

impl KdTree {
    fn new(mut p: Vec<P3>) -> Self {
        fn build(p: &mut [P3], axis: usize) {
            if p.len() <= 1 {
                return;
            }
            let mid = p.len() / 2;
            p.select_nth_unstable_by(mid, |a, b| a[axis].total_cmp(&b[axis]));
            let (l, r) = p.split_at_mut(mid);
            build(l, (axis + 1) % 3);
            build(&mut r[1..], (axis + 1) % 3);
        }
        build(&mut p, 0);
        KdTree(p)
    }

    /// Squared distance to the nearest point if it is below `bound`, else `bound`.
    fn nearest2(&self, q: P3, bound: f64) -> f64 {
        /// `rd`: squared distance from `q` to the cell of `p`, `off`: its per-axis parts (the bound tracked incrementally,
        /// so that a far child is searched only when its cell reaches into the ball of the best distance).
        fn go(p: &[P3], q: P3, axis: usize, rd: f64, off: P3, best: &mut f64) {
            if p.is_empty() {
                return;
            }
            let mid = p.len() / 2;
            let n = p[mid];
            let d = sub(n, q);
            *best = best.min(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
            let diff = q[axis] - n[axis];
            let (l, r) = (&p[..mid], &p[mid + 1..]);
            let (near, far) = if diff < 0.0 { (l, r) } else { (r, l) };
            let next = (axis + 1) % 3;
            go(near, q, next, rd, off, best);
            let far_rd = rd - off[axis] * off[axis] + diff * diff;
            if far_rd < *best {
                let mut far_off = off;
                far_off[axis] = diff;
                go(far, q, next, far_rd, far_off, best);
            }
        }
        let mut best = bound;
        go(&self.0, q, 0, 0.0, [0.0; 3], &mut best);
        best
    }
}

/// Wall samples at three spacings: the distance of a cell near the wall is found among the finest samples, the distance of
/// a cell farther away among coarser ones, so that the error of the distance (at most about the sample spacing) stays small
/// against the distance itself and the search stays cheap.
struct WallIndex {
    /// Tree and the largest distance \[m\] at which it decides.
    tiers: Vec<(KdTree, f64)>,
}

impl WallIndex {
    /// (sample spacing, largest distance it decides) in body lengths.
    const TIERS: [(f64, f64); 3] = [(SAMPLE_SPACING, 0.03), (4.0 * SAMPLE_SPACING, 0.3), (20.0 * SAMPLE_SPACING, f64::INFINITY)];

    fn new(nodes: &[P3], wall: &[[u32; 3]], length: f64) -> Self {
        Self { tiers: Self::TIERS.iter().map(|&(s, reach)| (KdTree::new(wall_samples(nodes, wall, s * length)), reach * length)).collect() }
    }

    /// Squared distance of `q` to the wall if it is below `bound`, else `bound`.
    fn distance2(&self, q: P3, bound: f64) -> f64 {
        for (tree, reach) in &self.tiers {
            let b = (reach * reach).min(bound);
            let d2 = tree.nearest2(q, b);
            if d2 < b || b == bound {
                return d2;
            }
        }
        bound
    }
}

/// Value at the fraction `q` (nearest rank) of the sorted `v`.
fn percentile(v: &[f32], q: f64) -> f32 {
    v[(((q * v.len() as f64).ceil() as usize).max(1) - 1).min(v.len() - 1)]
}

/// Band edges in metres for the body length `length` and the layer thickness `layer` (RANS): the band names and the
/// outer edges of all but the last band.
fn band_edges(length: f64, layer: Option<f64>) -> Vec<(String, f64)> {
    let mut edges: Vec<(String, f64)> = Vec::new();
    if let Some(t) = layer.filter(|t| *t > 0.0) {
        edges.push(("T".into(), t));
    }
    for (name, f) in [("0.01L", 0.01), ("0.1L", 0.1), ("L", 1.0)] {
        let x = f * length;
        if edges.last().is_none_or(|(_, e)| x > *e * (1.0 + 1e-9)) {
            edges.push((name.into(), x));
        }
    }
    edges
}

type M3 = [[f64; 3]; 3];

fn mul3(a: &M3, b: &M3) -> M3 {
    let mut c = [[0.0; 3]; 3];
    for (i, row) in c.iter_mut().enumerate() {
        for (j, v) in row.iter_mut().enumerate() {
            *v = (0..3).map(|k| a[i][k] * b[k][j]).sum();
        }
    }
    c
}

fn frobenius2(a: &M3) -> f64 {
    a.iter().flatten().map(|v| v * v).sum()
}

/// Inverse of `a` and its determinant (`None` when singular).
fn inv3(a: &M3) -> Option<(M3, f64)> {
    let c = |i: usize, j: usize| {
        let (r0, r1) = ((i + 1) % 3, (i + 2) % 3);
        let (c0, c1) = ((j + 1) % 3, (j + 2) % 3);
        a[r0][c0] * a[r1][c1] - a[r0][c1] * a[r1][c0]
    };
    let det = a[0][0] * c(0, 0) + a[0][1] * c(0, 1) + a[0][2] * c(0, 2);
    if det == 0.0 || !det.is_finite() {
        return None;
    }
    let mut inv = [[0.0; 3]; 3];
    for (i, row) in inv.iter_mut().enumerate() {
        for (j, v) in row.iter_mut().enumerate() {
            *v = c(j, i) / det;
        }
    }
    Some((inv, det))
}

/// Inverse of the matrix of the edges (columns `p1 - p0`, `p2 - p0`, `p3 - p0`) of the equilateral tetrahedron.
fn ideal_tet_inverse() -> M3 {
    let (s3, s23) = (3f64.sqrt(), (2.0f64 / 3.0).sqrt());
    inv3(&[[1.0, 0.5, 0.5], [0.0, s3 / 2.0, s3 / 6.0], [0.0, 0.0, s23]]).expect("the ideal tetrahedron is not flat").0
}

/// Inverse condition number of the tetrahedron `p` relative to the equilateral one, `3 / (|A| |A^-1|)` with the Frobenius
/// norm of `A = E W^-1` (`E`: edge matrix, `W`: that of the equilateral tetrahedron): 1 for the ideal shape, 0 for a flat
/// one. This is the SICN of gmsh (`minSICN`) of a tetrahedron, with the sign dropped (the writers give every cell a
/// positive orientation).
fn tet_sicn(p: &[P3], w_inv: &M3) -> f64 {
    let e: [P3; 3] = [sub(p[1], p[0]), sub(p[2], p[0]), sub(p[3], p[0])];
    let edges: M3 = [[e[0][0], e[1][0], e[2][0]], [e[0][1], e[1][1], e[2][1]], [e[0][2], e[1][2], e[2][2]]];
    let a = mul3(&edges, w_inv);
    match inv3(&a) {
        Some((ai, _)) => 3.0 / (frobenius2(&a) * frobenius2(&ai)).sqrt(),
        None => 0.0,
    }
}

/// Quality of the tetrahedra and of the layer top of a finished mesh, counted on the written SU2 file (not on the part
/// that was meshed before mirroring): the smallest SICN and how many tetrahedra are below 0.05 and 0.01 (the smallest
/// value alone is one cell), and for a prism layer the size jump on the faces at its top: the height of the tetrahedron on
/// a top face over the height of the last prism layer there, or the inverse, whichever is larger.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct QualityCounts {
    pub tets: usize,
    pub sicn_min: f64,
    pub sicn_below_0_05: usize,
    pub sicn_below_0_01: usize,
    /// Faces at the layer top that carry a tetrahedron (0 without a prism layer).
    pub bl_top_faces: usize,
    pub bl_top_ratio_max: f64,
    /// 99.9th percentile of the size jump.
    pub bl_top_ratio_p99_9: f64,
    pub bl_top_faces_above_10: usize,
    pub bl_top_faces_above_100: usize,
}

/// Smallest SICN of the tetrahedra of the SU2 mesh `su2` whose centroid lies in one of `boxes`
/// (`[xmin, ymin, zmin, xmax, ymax, zmax]`), and how many tetrahedra lie there (`f64::INFINITY` and 0 when none do).
pub fn tet_sicn_min_in(su2: &Path, boxes: &[[f64; 6]]) -> Result<(f64, usize)> {
    let m = read_su2(su2)?;
    let w_inv = ideal_tet_inverse();
    let (mut min, mut count) = (f64::INFINITY, 0usize);
    let mut at = 0usize;
    for &kind in &m.kind {
        let k = nodes_per_cell(kind).unwrap_or(0);
        let ids = &m.corner[at..at + k];
        at += k;
        if kind != TET {
            continue;
        }
        let p = [m.nodes[ids[0] as usize], m.nodes[ids[1] as usize], m.nodes[ids[2] as usize], m.nodes[ids[3] as usize]];
        let c = [0, 1, 2].map(|i| (p[0][i] + p[1][i] + p[2][i] + p[3][i]) / 4.0);
        if boxes.iter().any(|b| (0..3).all(|i| c[i] >= b[i] && c[i] <= b[i + 3])) {
            count += 1;
            min = min.min(tet_sicn(&p, &w_inv));
        }
    }
    Ok((min, count))
}

/// Cell sizes by distance from the wall and the quality counts of the SU2 mesh `su2` of a body of length `length` \[m\];
/// `layer`: the thickness of the prism layer (`None` without one).
pub fn analyse(su2: &Path, length: f64, layer: Option<f64>) -> Result<(Vec<SizeBand>, QualityCounts)> {
    if !(length.is_finite() && length > 0.0) {
        bail!("the body length must be positive");
    }
    let m = read_su2(su2)?;
    let edges = band_edges(length, layer);
    let wall = (!m.wall.is_empty()).then(|| WallIndex::new(&m.nodes, &m.wall, length));
    let reach2 = edges.last().map_or(f64::INFINITY, |(_, e)| e * e);
    let layered = layer.is_some_and(|t| t > 0.0);
    let w_inv = ideal_tet_inverse();
    let mut sizes: Vec<Vec<f32>> = vec![Vec::new(); edges.len() + 1];
    let mut q = QualityCounts { sicn_min: f64::INFINITY, ..Default::default() };
    // Top faces of the prisms (sorted node triple) with the height of the prism there, and the nodes of any prism.
    let mut tops: Vec<([u32; 3], f32)> = Vec::new();
    let mut prism_node = vec![false; m.nodes.len()];
    let mut at = 0usize;
    for &kind in &m.kind {
        let k = nodes_per_cell(kind).unwrap_or(0);
        let mut buf = [[0.0; 3]; 8];
        for (b, &i) in buf.iter_mut().zip(&m.corner[at..at + k]) {
            *b = m.nodes[i as usize];
        }
        let p = &buf[..k];
        let ids = &m.corner[at..at + k];
        at += k;
        if kind == TET {
            let s = tet_sicn(p, &w_inv);
            q.tets += 1;
            q.sicn_min = q.sicn_min.min(s);
            q.sicn_below_0_05 += usize::from(s < 0.05);
            q.sicn_below_0_01 += usize::from(s < 0.01);
        } else if kind == PRISM {
            let height = (0..3).map(|i| norm(sub(p[3 + i], p[i]))).sum::<f64>() / 3.0;
            let mut top = [ids[3], ids[4], ids[5]];
            top.sort_unstable();
            tops.push((top, height as f32));
            for &i in ids {
                prism_node[i as usize] = true;
            }
        }
        let Some(vol) = cell_volume(kind, p) else { continue };
        let band = if kind == PRISM && layered {
            0
        } else {
            let c = p.iter().fold([0.0; 3], |a, x| [a[0] + x[0], a[1] + x[1], a[2] + x[2]]).map(|v| v / k as f64);
            // The squared distance is only needed up to the outermost edge: farther cells are in the last band.
            let d2 = wall.as_ref().map_or(f64::INFINITY, |w| w.distance2(c, reach2 * (1.0 + 1e-9)));
            edges.iter().position(|(_, e)| d2 <= e * e).unwrap_or(edges.len())
        };
        sizes[band].push(vol.cbrt() as f32);
    }
    if q.tets == 0 {
        q.sicn_min = 0.0;
    }
    // The tetrahedron on each top face of the prisms.
    if !tops.is_empty() {
        tops.sort_unstable_by_key(|t| t.0);
        let mut jumps: Vec<f32> = Vec::new();
        let mut at = 0usize;
        for &kind in &m.kind {
            let k = nodes_per_cell(kind).unwrap_or(0);
            let ids = &m.corner[at..at + k];
            at += k;
            if kind != TET {
                continue;
            }
            let p = [m.nodes[ids[0] as usize], m.nodes[ids[1] as usize], m.nodes[ids[2] as usize], m.nodes[ids[3] as usize]];
            for face in [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]] {
                if !face.iter().all(|&i| prism_node[ids[i] as usize]) {
                    continue;
                }
                let mut key = [ids[face[0]], ids[face[1]], ids[face[2]]];
                key.sort_unstable();
                let Ok(hit) = tops.binary_search_by_key(&key, |t| t.0) else { continue };
                let (a, b, c) = (p[face[0]], p[face[1]], p[face[2]]);
                let cr = cross(sub(b, a), sub(c, a));
                let area = 0.5 * norm(cr);
                let h_tet = 3.0 * tet_volume(p[0], p[1], p[2], p[3]) / area;
                let h_last = tops[hit].1 as f64;
                if area > 0.0 && h_last > 0.0 && h_tet > 0.0 {
                    jumps.push((h_tet / h_last).max(h_last / h_tet) as f32);
                }
            }
        }
        jumps.sort_unstable_by(f32::total_cmp);
        q.bl_top_faces = jumps.len();
        if let Some(&max) = jumps.last() {
            q.bl_top_ratio_max = max as f64;
            q.bl_top_ratio_p99_9 = percentile(&jumps, 0.999) as f64;
            q.bl_top_faces_above_10 = jumps.len() - jumps.partition_point(|&v| v <= 10.0);
            q.bl_top_faces_above_100 = jumps.len() - jumps.partition_point(|&v| v <= 100.0);
        }
    }
    let mut out = Vec::with_capacity(sizes.len());
    for (i, mut v) in sizes.into_iter().enumerate() {
        v.sort_unstable_by(f32::total_cmp);
        let lo = if i == 0 { ("0".to_string(), 0.0) } else { edges[i - 1].clone() };
        let hi = edges.get(i).cloned();
        out.push(SizeBand {
            name: format!("{}..{}", lo.0, hi.as_ref().map_or("R", |h| h.0.as_str())),
            from_m: lo.1,
            to_m: hi.map(|h| h.1),
            cells: v.len(),
            median_m: (!v.is_empty()).then(|| percentile(&v, 0.5) as f64),
            p90_m: (!v.is_empty()).then(|| percentile(&v, 0.9) as f64),
        });
    }
    Ok((out, q))
}

/// The size bands alone (see [`analyse`]).
pub fn size_bands(su2: &Path, length: f64, layer: Option<f64>) -> Result<Vec<SizeBand>> {
    Ok(analyse(su2, length, layer)?.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_tmp::TempDir;
    use std::fmt::Write;

    /// A box `[0,1] x [0,1] x [0,height]` of cubes of size `h` cut into six tetrahedra each, over a wall that is the
    /// square `z = 0` (triangles of size `h` too), written as an SU2 file. The cell length of a tetrahedron of that cut is
    /// `(h^3 / 6)^(1/3)`.
    fn box_mesh(h: f64, height: f64, prisms: bool) -> String {
        let (nx, nz) = ((1.0 / h).round() as usize, (height / h).round() as usize);
        let id = |i: usize, j: usize, k: usize| (k * (nx + 1) + j) * (nx + 1) + i;
        let mut cells = Vec::new();
        for k in 0..nz {
            for j in 0..nx {
                for i in 0..nx {
                    let c = |a: usize, b: usize, d: usize| id(i + a, j + b, k + d);
                    if prisms && k == 0 {
                        // Two prisms over the square at the wall.
                        cells.push(format!("13 {} {} {} {} {} {}", c(0, 0, 0), c(1, 0, 0), c(1, 1, 0), c(0, 0, 1), c(1, 0, 1), c(1, 1, 1)));
                        cells.push(format!("13 {} {} {} {} {} {}", c(0, 0, 0), c(1, 1, 0), c(0, 1, 0), c(0, 0, 1), c(1, 1, 1), c(0, 1, 1)));
                        continue;
                    }
                    // Kuhn cut along the diagonal (0,0,0)-(1,1,1).
                    for path in [[0, 1, 3, 7], [0, 1, 5, 7], [0, 2, 3, 7], [0, 2, 6, 7], [0, 4, 5, 7], [0, 4, 6, 7]] {
                        let v: Vec<usize> = path.iter().map(|&b: &usize| c(b & 1, (b >> 1) & 1, (b >> 2) & 1)).collect();
                        cells.push(format!("10 {} {} {} {}", v[0], v[1], v[2], v[3]));
                    }
                }
            }
        }
        let mut s = format!("NDIME= 3\nNELEM= {}\n", cells.len());
        for (n, c) in cells.iter().enumerate() {
            writeln!(s, "{c} {n}").unwrap();
        }
        writeln!(s, "NPOIN= {}", (nx + 1) * (nx + 1) * (nz + 1)).unwrap();
        for k in 0..=nz {
            for j in 0..=nx {
                for i in 0..=nx {
                    writeln!(s, "{} {} {} {}", i as f64 * h, j as f64 * h, k as f64 * h, id(i, j, k)).unwrap();
                }
            }
        }
        let mut wall = Vec::new();
        for j in 0..nx {
            for i in 0..nx {
                wall.push(format!("5 {} {} {}", id(i, j, 0), id(i + 1, j, 0), id(i + 1, j + 1, 0)));
                wall.push(format!("5 {} {} {}", id(i, j, 0), id(i + 1, j + 1, 0), id(i, j + 1, 0)));
            }
        }
        writeln!(s, "NMARK= 2\nMARKER_TAG= wall\nMARKER_ELEMS= {}", wall.len()).unwrap();
        for w in wall {
            writeln!(s, "{w}").unwrap();
        }
        writeln!(s, "MARKER_TAG= farfield\nMARKER_ELEMS= 1\n5 0 1 2").unwrap();
        s
    }

    fn write(dir: &Path, text: &str) -> std::path::PathBuf {
        let p = dir.join("mesh.su2");
        std::fs::write(&p, text).unwrap();
        p
    }

    #[test]
    fn volumes_of_the_cell_types() {
        let tet = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        assert!((cell_volume(TET, &tet).unwrap() - 1.0 / 6.0).abs() < 1e-15);
        let prism = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [0.0, 1.0, 1.0]];
        assert!((cell_volume(PRISM, &prism).unwrap() - 0.5).abs() < 1e-15);
        let pyramid = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.5, 0.5, 1.0]];
        assert!((cell_volume(PYRAMID, &pyramid).unwrap() - 1.0 / 3.0).abs() < 1e-15);
        let hex = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 3.0], [2.0, 0.0, 3.0], [2.0, 1.0, 3.0], [0.0, 1.0, 3.0]];
        assert!((cell_volume(HEX, &hex).unwrap() - 6.0).abs() < 1e-12);
        assert!(cell_volume(9, &tet).is_none());
    }

    #[test]
    fn sicn_is_one_for_the_equilateral_tetrahedron_and_small_for_a_sliver() {
        let w = ideal_tet_inverse();
        let (s3, s23) = (3f64.sqrt(), (2.0f64 / 3.0).sqrt());
        let ideal = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.5, s3 / 2.0, 0.0], [0.5, s3 / 6.0, s23]];
        assert!((tet_sicn(&ideal, &w) - 1.0).abs() < 1e-12);
        // Scaling, rotation (swapping axes) and the vertex order do not change it.
        let moved: Vec<P3> = ideal.iter().map(|p| [3.0 * p[2] + 1.0, 3.0 * p[0], 3.0 * p[1]]).collect();
        assert!((tet_sicn(&moved, &w) - 1.0).abs() < 1e-12);
        let swapped = [ideal[1], ideal[0], ideal[2], ideal[3]];
        assert!((tet_sicn(&swapped, &w) - 1.0).abs() < 1e-12);
        // A tetrahedron whose apex is nearly in the plane of the base (a sliver) and a flat one.
        let sliver = [ideal[0], ideal[1], ideal[2], [0.5, s3 / 6.0, 0.001]];
        assert!(tet_sicn(&sliver, &w) < 0.01 && tet_sicn(&sliver, &w) > 0.0);
        let flat = [ideal[0], ideal[1], ideal[2], [0.5, 0.2, 0.0]];
        assert_eq!(tet_sicn(&flat, &w), 0.0);
        // The tetrahedra of a cube cut along its diagonal (the six of the test meshes) have a SICN of about 0.72.
        let kuhn = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [1.0, 1.0, 1.0]];
        let q = tet_sicn(&kuhn, &w);
        assert!(q > 0.6 && q < 0.8, "{q}");
    }

    #[test]
    fn quality_counts_follow_the_cells_and_the_layer_top() {
        let dir = TempDir::new("size_bands_quality");
        // The tetrahedra of the cut cubes are all alike: no cell below 0.05 or 0.01. The layer top (z = 0.05) is covered by
        // 800 triangles, each carrying a tetrahedron of the height of the prism below: the jump is 1 everywhere.
        let p = write(&dir, &box_mesh(0.05, 0.5, true));
        let (_, q) = analyse(&p, 1.0, Some(0.05)).unwrap();
        assert_eq!(q.tets, 20 * 20 * 9 * 6);
        assert!(q.sicn_min > 0.6 && q.sicn_below_0_05 == 0 && q.sicn_below_0_01 == 0, "{q:?}");
        assert_eq!(q.bl_top_faces, 800);
        assert!((q.bl_top_ratio_max - 1.0).abs() < 1e-3 && (q.bl_top_ratio_p99_9 - 1.0).abs() < 1e-3, "{q:?}");
        assert_eq!((q.bl_top_faces_above_10, q.bl_top_faces_above_100), (0, 0));
        // Without a prism layer there are no top faces.
        let p = write(&dir, &box_mesh(0.05, 0.5, false));
        let (_, q) = analyse(&p, 1.0, None).unwrap();
        assert_eq!((q.tets, q.bl_top_faces, q.bl_top_ratio_max), (20 * 20 * 10 * 6, 0, 0.0));
    }

    #[test]
    fn kd_tree_finds_the_nearest_sample() {
        let mut pts = Vec::new();
        let mut seed = 12345u64;
        let mut rnd = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        for _ in 0..500 {
            pts.push([rnd(), rnd(), rnd()]);
        }
        let tree = KdTree::new(pts.clone());
        for _ in 0..200 {
            let q = [rnd() * 1.4 - 0.2, rnd() * 1.4 - 0.2, rnd() * 1.4 - 0.2];
            let want = pts.iter().map(|p| (p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).fold(f64::INFINITY, f64::min);
            assert!((tree.nearest2(q, 1e9) - want).abs() < 1e-15);
            // A bound below the distance returns the bound.
            assert_eq!(tree.nearest2(q, want * 0.5), want * 0.5);
        }
    }

    #[test]
    fn edges_skip_a_layer_thicker_than_a_band() {
        let n = |l: f64, t: Option<f64>| band_edges(l, t).into_iter().map(|e| e.0).collect::<Vec<_>>();
        assert_eq!(n(0.3, None), ["0.01L", "0.1L", "L"]);
        assert_eq!(n(0.3, Some(0.001)), ["T", "0.01L", "0.1L", "L"]);
        // The Basic Finner layer (5.56 mm on 0.3 m) is thicker than 0.01 L = 3 mm.
        assert_eq!(n(0.3, Some(0.00556)), ["T", "0.1L", "L"]);
        assert_eq!(n(0.3, Some(0.0)), ["0.01L", "0.1L", "L"]);
    }

    #[test]
    fn bands_count_the_cells_and_measure_their_size() {
        let dir = TempDir::new("size_bands");
        // Cubes of 0.05 up to z = 1.5: heights of the cell centres 0.01..1.49; L = 1, edges 0.01, 0.1, 1.
        let p = write(&dir, &box_mesh(0.05, 1.5, false));
        let b = size_bands(&p, 1.0, None).unwrap();
        assert_eq!(b.iter().map(|x| x.name.as_str()).collect::<Vec<_>>(), ["0..0.01L", "0.01L..0.1L", "0.1L..L", "L..R"]);
        assert_eq!(b.iter().map(|x| x.cells).sum::<usize>(), 20 * 20 * 30 * 6);
        // Tetrahedra of a cube have centres at z = 0.05 (k + 1/4 or 3/4 of the height ...): none below 0.01.
        assert_eq!(b[0].cells, 0);
        assert!(b[0].median_m.is_none() && b[0].p90_m.is_none());
        let h = (0.05f64.powi(3) / 6.0).cbrt();
        for band in &b[1..] {
            assert!((band.median_m.unwrap() - h).abs() < 1e-6 && (band.p90_m.unwrap() - h).abs() < 1e-6, "{band:?}");
        }
        // Centres below 0.1 L: the first two layers of cubes (z < 0.1) have centres from 0.0125 to 0.0875; with the wall
        // sampled at 0.001 the distance is that height (+ at most 0.001): the cells of two layers.
        assert_eq!(b[1].cells, 20 * 20 * 2 * 6);
        assert_eq!(b[2].cells, 20 * 20 * (20 - 2) * 6);
        assert_eq!(b[3].cells, 20 * 20 * 10 * 6);
        assert_eq!((b[1].from_m, b[1].to_m, b[3].to_m), (0.01, Some(0.1), None));
    }

    #[test]
    fn prisms_are_the_layer_and_the_rest_follows_the_distance() {
        let dir = TempDir::new("size_bands_layer");
        let p = write(&dir, &box_mesh(0.05, 0.5, true));
        // The layer is 0.05 thick: the prisms of the first row (two per square) are in it, the other cells by distance.
        let b = size_bands(&p, 1.0, Some(0.05)).unwrap();
        assert_eq!(b.iter().map(|x| x.name.as_str()).collect::<Vec<_>>(), ["0..T", "T..0.1L", "0.1L..L", "L..R"]);
        assert_eq!(b[0].cells, 20 * 20 * 2);
        let prism = (0.05f64.powi(3) / 2.0).cbrt();
        assert!((b[0].median_m.unwrap() - prism).abs() < 1e-6);
        assert_eq!(b.iter().map(|x| x.cells).sum::<usize>(), 20 * 20 * 2 + 20 * 20 * 9 * 6);
        assert_eq!(b[1].cells, 20 * 20 * 6);
        assert_eq!(b[2].cells, 20 * 20 * 8 * 6);
        assert_eq!(b[3].cells, 0);
    }

    #[test]
    fn a_mesh_that_cannot_be_read_is_an_error() {
        let dir = TempDir::new("size_bands_bad");
        assert!(size_bands(&dir.join("missing.su2"), 1.0, None).is_err());
        let p = write(&dir, "NDIME= 3\nNELEM= 1\n10 0 1 2 9 0\nNPOIN= 3\n0 0 0 0\n1 0 0 1\n0 1 0 2\n");
        assert!(size_bands(&p, 1.0, None).unwrap_err().to_string().contains("node that does not exist"));
        let p = write(&dir, "NDIME= 3\nNELEM= 1\n10 0 1 2\n");
        assert!(size_bands(&p, 1.0, None).is_err());
        assert!(size_bands(&p, 0.0, None).is_err());
    }
}
