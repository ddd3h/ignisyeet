// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! `surface = "step"` with the real gmsh / SU2 tools on the fixture `examples/sample_rocket.step` (the sample rocket
//! with a launch lug and two rail buttons). Needs `IGNISYEET_CFD_PREFIX` (or the tools in `PATH`); run with
//! `cargo test --release -p cfd --test real_step -- --ignored --test-threads 1`.

#[path = "../../../testutil/tmp.rs"]
mod test_tmp;
use cfd::{BaseTreatment, CfdOptions, FlowModel, ResourceBudget, StepUnit, SurfaceKind};
use geom::stl::Triangle;
use geom::{extract, ExtractOptions, Vec3};
use std::path::{Path, PathBuf};
use test_tmp::TempDir;

fn examples() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples")
}

fn sample_stl() -> (Vec<Triangle>, geom::Geometry) {
    let raw: Vec<Triangle> = geom::stl::read_stl(&examples().join("sample_rocket.stl")).unwrap().into_iter().map(|t| t.map(|v| v * 0.001)).collect();
    let g = extract(&raw, &ExtractOptions::default()).unwrap();
    (raw, g)
}

fn step_options() -> CfdOptions {
    CfdOptions {
        surface: SurfaceKind::Step,
        step_file: examples().join("sample_rocket.step"),
        base_treatment: Some(BaseTreatment::Fairing),
        machs: vec![0.8],
        alphas_deg: vec![0.0, 4.0],
        wall_size: 0.005,
        ranks_per_case: 4,
        parallel_cases: 1,
        ..Default::default()
    }
}

fn budget() -> ResourceBudget {
    ResourceBudget { threads: 4, memory_bytes: Some(8_000_000_000) }
}

fn tmp(name: &str) -> TempDir {
    TempDir::new(&format!("step_{name}"))
}

/// Cells (SU2 type, nodes), node coordinates and marker tags of an SU2 mesh file.
type Su2Mesh = (Vec<(u32, Vec<usize>)>, Vec<[f64; 3]>, Vec<String>);

fn read_su2(path: &Path) -> Su2Mesh {
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let (mut cells, mut nodes, mut marks) = (Vec::new(), Vec::new(), Vec::new());
    let count = |l: &str| l.split('=').nth(1).unwrap().trim().parse::<usize>().unwrap();
    while let Some(l) = lines.next() {
        if l.starts_with("NELEM=") {
            for _ in 0..count(l) {
                let v: Vec<usize> = lines.next().unwrap().split_whitespace().map(|v| v.parse().unwrap()).collect();
                cells.push((v[0] as u32, v[1..v.len() - 1].to_vec()));
            }
        } else if l.starts_with("NPOIN=") {
            for _ in 0..count(l) {
                let v: Vec<f64> = lines.next().unwrap().split_whitespace().take(3).map(|v| v.parse().unwrap()).collect();
                nodes.push([v[0], v[1], v[2]]);
            }
        } else if let Some(tag) = l.strip_prefix("MARKER_TAG=") {
            let n = count(lines.next().unwrap());
            for _ in 0..n {
                lines.next();
            }
            marks.push(tag.trim().to_string());
        }
    }
    (cells, nodes, marks)
}

/// Signed volume of an SU2 cell (tetrahedron 10, prism 13 in the VTK node order).
fn su2_volume(kind: u32, c: &[usize], x: &[[f64; 3]]) -> f64 {
    let p = |i: usize| Vec3::new(x[c[i]][0], x[c[i]][1], x[c[i]][2]);
    let tet = |a: usize, b: usize, cc: usize, d: usize| (p(b) - p(a)).cross(p(cc) - p(a)).dot(p(d) - p(a)) / 6.0;
    match kind {
        10 => tet(0, 1, 2, 3),
        13 => tet(0, 2, 1, 3) + tet(2, 1, 3, 5) + tet(1, 3, 5, 4),
        _ => panic!("unexpected cell type {kind}"),
    }
}

/// Runs SU2 for one iteration on `mesh` and returns its log.
fn su2_one_iteration(opt: &CfdOptions, dir: &Path, mesh: &Path, markers: &[String]) -> String {
    let tools = cfd::tools::check_tools(opt, &[]);
    let su2 = tools.su2.path.clone().expect("SU2_CFD");
    let wall: Vec<&str> = markers.iter().map(String::as_str).filter(|m| *m == "wall" || *m == "base").collect();
    let sym = if markers.iter().any(|m| m == "symmetry") { "MARKER_SYM= ( symmetry )\n" } else { "" };
    let cfg = dir.join("one_iteration.cfg");
    std::fs::write(
        &cfg,
        format!(
            "SOLVER= EULER\nMACH_NUMBER= 0.8\nAOA= 4.0\nFREESTREAM_PRESSURE= 101325.0\nFREESTREAM_TEMPERATURE= 288.15\nREF_LENGTH= 0.1\nREF_AREA= 0.00785\n\
             MARKER_EULER= ( {} )\nMARKER_FAR= ( farfield )\n{sym}MARKER_MONITORING= ( {} )\nNUM_METHOD_GRAD= WEIGHTED_LEAST_SQUARES\nCFL_NUMBER= 1.0\n\
             CONV_NUM_METHOD_FLOW= ROE\nITER= 1\nMESH_FILENAME= {}\nMESH_FORMAT= SU2\nOUTPUT_FILES= NONE\n",
            wall.join(", "),
            wall.join(", "),
            mesh.display()
        ),
    )
    .unwrap();
    let out = cfd::tools::command(&su2, tools.prefix.as_deref()).arg("-t").arg("4").arg(&cfg).current_dir(dir).output().unwrap();
    let log = format!("{}{}", String::from_utf8_lossy(&out.stdout), String::from_utf8_lossy(&out.stderr));
    assert!(out.status.success() && log.contains("Exit Success"), "{log}");
    log
}

#[test]
#[ignore = "needs SU2 and gmsh (IGNISYEET_CFD_PREFIX); about 5 minutes"]
fn step_fixture_meshes_the_full_domain_and_su2_reads_it() {
    let (raw, g) = sample_stl();
    let dir = tmp("euler");
    let t = std::time::Instant::now();
    let m = cfd::mesh_only(&g, &step_options(), &aero::AeroOptions::default(), &dir, &budget(), Some(&raw)).unwrap();
    let info = m.step.as_ref().unwrap();
    eprintln!("{:?} in {:.1?}\n{}", m.stats, t.elapsed(), info.summary());
    // The lug and the buttons make the shape asymmetric about both planes: full domain.
    assert_eq!((info.symmetry.chosen.as_str(), info.symmetry.meshed.as_str(), info.domain.as_str()), ("none", "full", "full"));
    assert!(!info.symmetry.y.symmetric && !info.symmetry.z.symmetric);
    // Registered against the STL; the three details are STEP-only regions.
    assert!(info.registration.ok() && info.registration.stl_to_step.max < info.registration.threshold, "{}", info.registration.summary());
    assert_eq!(info.registration.step_only_regions, 3, "{}", info.registration.summary());
    assert!(info.registration.bbox_offsets.iter().all(|d| d.abs() < 1e-3), "{:?}", info.registration.bbox_offsets);
    assert_eq!((info.solids, info.format.as_str(), info.file_unit_m), (1, "step", Some(0.001)));
    // The lug wall (0.775 mm) sets the smallest size: the lower bound wall_size / 8.
    assert!(info.smallest_feature < 0.001 && (info.min_size - 0.005 / 8.0).abs() < 1e-12, "{} {}", info.smallest_feature, info.min_size);
    assert_eq!(info.base_treatment, "fairing");
    assert!(m.stats.cells > 200_000 && m.stats.cells_bad == 0, "{:?}", m.stats);
    let (cells, nodes, marks) = read_su2(&m.su2);
    assert_eq!(cells.len(), m.stats.cells);
    assert!(cells.iter().all(|(k, c)| su2_volume(*k, c, &nodes) > 0.0));
    assert_eq!(marks, ["wall", "base", "farfield"]);
    assert!(nodes.iter().any(|p| p[1] < -1.0) && nodes.iter().any(|p| p[2] < -1.0), "full box farfield");
    let log = su2_one_iteration(&step_options(), &dir, &m.su2, &marks);
    assert!(log.contains("All volume elements are correctly oriented") || !log.contains("elements are not correctly oriented"), "{log}");
    // The cached mesh is reused.
    let again = cfd::mesh_only(&g, &step_options(), &aero::AeroOptions::default(), &dir, &budget(), Some(&raw)).unwrap();
    assert!(again.cached && again.hash == m.hash);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
#[ignore = "needs gmsh (IGNISYEET_CFD_PREFIX)"]
fn step_registration_catches_a_wrong_unit() {
    let (raw, g) = sample_stl();
    let dir = tmp("unit");
    // The fixture is in millimetres; read as metres it is 1000 times too large.
    let opt = CfdOptions { step_unit: StepUnit::M, ..step_options() };
    let (reg, _) = cfd::step_mesh::check_step(&opt, &g, &raw, &dir).unwrap();
    assert!(!reg.ok());
    let e = reg.check(&opt.step_file).unwrap_err().to_string();
    assert!(e.contains("does not describe the same rocket") && e.contains("units") && e.contains("millimetres but read as metres"), "{e}");
    let e = cfd::mesh_only(&g, &opt, &aero::AeroOptions::default(), &dir, &budget(), Some(&raw)).unwrap_err().to_string();
    assert!(e.contains("step_unit"), "{e}");
    // The right unit given explicitly: the same shape as `auto`.
    let (reg, d) = cfd::step_mesh::check_step(&CfdOptions { step_unit: StepUnit::Mm, ..step_options() }, &g, &raw, &dir).unwrap();
    assert!(reg.ok() && d.chosen == "none", "{}", reg.summary());
    let _ = std::fs::remove_dir_all(&dir);
}

/// Writes the fixture without the lug and the buttons (symmetric about y = 0 and z = 0) with the generator script.
fn symmetric_step(dir: &Path) -> PathBuf {
    let (raw, g) = sample_stl();
    let (profile, fins) = cfd::mesh::cad_description(&g);
    let f = fins.clone().unwrap();
    let (mut s, mut c) = (0.0, 0.0);
    for v in cfd::surface::to_cfd_frame(&raw, &g).iter().flatten() {
        if v.y.hypot(v.z) > f.body_radius + 0.5 * f.span {
            let a = f.count as f64 * (v.z.atan2(v.y) - std::f64::consts::FRAC_PI_2);
            (s, c) = (s + a.sin(), c + a.cos());
        }
    }
    let out = dir.join("symmetric.step");
    std::fs::create_dir_all(dir).unwrap();
    let params = serde_json::json!({
        "profile": profile, "fins": fins, "fin_roll_deg": s.atan2(c).to_degrees() / f.count as f64, "length": g.length,
        "affine": cfd::step_mesh::cfd_affine(&g), "out": out, "details": false,
    });
    std::fs::write(dir.join("gen.json"), params.to_string()).unwrap();
    let tools = cfd::tools::check_tools(&CfdOptions::default(), &[]);
    let st = cfd::tools::command(tools.gmsh.path.as_ref().unwrap(), tools.prefix.as_deref())
        .arg(Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/sample_step.py"))
        .arg(dir.join("gen.json"))
        .status()
        .unwrap();
    assert!(st.success());
    out
}

#[test]
#[ignore = "needs gmsh (IGNISYEET_CFD_PREFIX)"]
fn symmetric_step_uses_the_quarter_and_half_domains() {
    let (raw, g) = sample_stl();
    let dir = tmp("sym");
    let file = symmetric_step(&dir.join("cad"));
    let opt = CfdOptions { step_file: file, ..step_options() };
    let (reg, d) = cfd::step_mesh::check_step(&opt, &g, &raw, &dir).unwrap();
    assert!(reg.ok() && reg.step_only_regions == 0, "{}", reg.summary());
    assert!(d.y.symmetric && d.z.symmetric, "{}", d.summary());
    assert_eq!((d.chosen.as_str(), d.meshed.as_str()), ("axisymmetric", "quarter"));
    // RANS never meshes the quarter.
    let (_, r) = cfd::step_mesh::check_step(&CfdOptions { model: FlowModel::Rans, base_treatment: None, ..opt.clone() }, &g, &raw, &dir.join("rans")).unwrap();
    assert_eq!(r.meshed, "half");
    // Euler: the quarter mirrored about z = 0 and kept as the SU2 half domain, or the half when OpenCASCADE cannot cut
    // the quarter from the imported shape (the edge y = z = 0 runs through the nose tip).
    let m = cfd::mesh_only(&g, &opt, &aero::AeroOptions::default(), &dir, &budget(), Some(&raw)).unwrap();
    let info = m.step.as_ref().unwrap();
    eprintln!("{}", info.summary());
    assert!(info.domain == "quarter_half" || (info.domain == "half" && info.symmetry.reason.contains("quarter domain cannot be cut")), "{}", info.domain);
    let (cells, nodes, marks) = read_su2(&m.su2);
    assert_eq!(marks, ["wall", "base", "farfield", "symmetry"]);
    assert!(cells.iter().all(|(k, c)| su2_volume(*k, c, &nodes) > 0.0));
    assert!(nodes.iter().all(|p| p[1] >= 0.0) && nodes.iter().any(|p| p[2] < -1.0));
    su2_one_iteration(&opt, &dir, &m.su2, &marks);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
#[ignore = "needs gmsh (IGNISYEET_CFD_PREFIX); about 10 minutes"]
fn rans_on_the_step_fixture_is_valid_or_names_the_sharp_edges() {
    let (raw, g) = sample_stl();
    let dir = tmp("rans");
    let opt = CfdOptions { model: FlowModel::Rans, base_treatment: None, machs: vec![0.8, 2.0], ..step_options() };
    let t = std::time::Instant::now();
    match cfd::mesh_only(&g, &opt, &aero::AeroOptions::default(), &dir, &budget(), Some(&raw)) {
        Ok(m) => {
            eprintln!("RANS mesh of the STEP fixture: {:?} in {:.1?}", m.stats, t.elapsed());
            let s = &m.stats;
            assert_eq!(s.bl_invalid, 0);
            // Thin columns at the lug and the rail buttons grow by the layer ratio only over their top layers, and the
            // tetrahedra on them start from their last layer (gap mode): the size jump stays below 8 at the 99th
            // percentile (14.5 without both).
            assert!(s.bl_top_ratio_p99 < 8.0, "{s:?}");
            assert!(s.by_type.get("Prism 6").copied().unwrap_or(0) > 100_000, "{:?}", s.by_type);
            let (cells, nodes, marks) = read_su2(&m.su2);
            assert!(cells.iter().all(|(k, c)| su2_volume(*k, c, &nodes) > 0.0));
            assert_eq!(marks, ["wall", "base", "farfield"]);
        }
        Err(e) => {
            let e = e.to_string();
            eprintln!("RANS mesh of the STEP fixture failed after {:.1?}: {e}", t.elapsed());
            assert!(e.contains("use model = \"euler\", or round the sharp edges"), "{e}");
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
#[ignore = "needs the python of the CFD tools with numpy (IGNISYEET_CFD_PREFIX)"]
fn bl_layer_finds_opposite_walls_and_crossing_columns_and_pads_thin_columns() {
    // Two parallel plates 4 mm apart (the slot under a rail button flange) and a single plate.
    let dir = tmp("bl_gap");
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("bl_layer.py"), cfd::mesh::BL_LAYER).unwrap();
    std::fs::write(
        dir.join("check.py"),
        r#"import sys
import numpy as np
import bl_layer as b
g = np.linspace(0, 0.05, 11)
X, Y = np.meshgrid(g, g)
P = np.c_[X.ravel(), Y.ravel()]
T = np.array([t for i in range(10) for j in range(10) for t in ([i * 11 + j, i * 11 + j + 1, i * 11 + j + 12], [i * 11 + j, i * 11 + j + 12, i * 11 + j + 11])])
low, up = np.c_[P, np.zeros(len(P))], np.c_[P, np.full(len(P), 0.004)]
x = np.vstack([low, up])
n = np.vstack([np.tile([0, 0, 1.0], (len(P), 1)), np.tile([0, 0, -1.0], (len(P), 1))])
tri = np.vstack([T, T + len(P)])
d = b.wall_hits(x, n, tri, 0.05, 0.005)
assert abs(d.min() - 0.004) < 1e-12 and abs(d.max() - 0.004) < 1e-12, d
assert np.isinf(b.wall_hits(low, n[: len(P)], T, 0.05, 0.005)).all()
cap = b.column_collisions(x, n, np.full(len(x), 0.01), np.full(len(x), 0.005))
assert (cap < 0.004).all(), cap
assert np.isinf(b.column_collisions(low, n[: len(P)], np.full(len(P), 0.01), np.full(len(P), 0.005))).all()
# Padded heights: the full column is the geometric one, a thin column keeps the growth and a large last layer.
h1, nl = 5.71e-7, 49
full = h1 * (1.2 ** nl - 1.0) / 0.2
s = b.column_heights_padded(h1, nl, np.array([full, 1e-4, 1e-3]), 1.2)
g = b.column_heights(h1, nl, np.array([full]))
assert np.abs(s[:, 0] - g[:, 0]).max() < 1e-5 * full
assert np.allclose(s[-1], [full, 1e-4, 1e-3])
d = np.diff(s, axis=0)
assert d.min() > 0.0 and (d[1:] / d[:-1]).max() < 1.2 + 1e-9
assert d[-1, 1] > 0.1 * 1e-4 and d[-1, 2] > 0.15 * 1e-3, d[-1]
print("BL_OK")
"#,
    )
    .unwrap();
    let tools = cfd::tools::check_tools(&CfdOptions::default(), &[]);
    let out = cfd::tools::command(tools.gmsh.path.as_ref().unwrap(), tools.prefix.as_deref()).arg(dir.join("check.py")).current_dir(&dir).output().unwrap();
    let log = format!("{}{}", String::from_utf8_lossy(&out.stdout), String::from_utf8_lossy(&out.stderr));
    assert!(out.status.success() && log.contains("BL_OK"), "{log}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
#[ignore = "needs gmsh (IGNISYEET_CFD_PREFIX)"]
fn symmetry_check_accepts_the_basic_finner_and_rejects_the_lug_and_buttons() {
    let dir = tmp("symtol");
    // Basic Finner (0.3 m): symmetric about y = 0 and z = 0; the B-spline projection accuracy exceeds SYMMETRY_TOL x L.
    let raw: Vec<Triangle> =
        geom::stl::read_stl(&examples().join("basic_finner/basic_finner.stl")).unwrap().into_iter().map(|t| t.map(|v| v * 0.001)).collect();
    let g = extract(&raw, &ExtractOptions::default()).unwrap();
    let opt = CfdOptions { step_file: examples().join("basic_finner/basic_finner.step"), base_treatment: Some(BaseTreatment::Flat), ..step_options() };
    let (_, d) = cfd::step_mesh::check_step(&opt, &g, &raw, &dir.join("finner")).unwrap();
    assert!(d.y.symmetric && d.z.symmetric, "{}", d.summary());
    assert_eq!(d.chosen, "axisymmetric");
    // The sample rocket with its lug and two rail buttons is not symmetric.
    let (raw, g) = sample_stl();
    let (_, d) = cfd::step_mesh::check_step(&step_options(), &g, &raw, &dir.join("sample")).unwrap();
    assert!(!d.y.symmetric || !d.z.symmetric, "{}", d.summary());
    assert_eq!(d.chosen, "none");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
#[ignore = "needs gmsh (IGNISYEET_CFD_PREFIX); about 1 minute"]
fn fairing_of_the_basic_finner_starts_at_the_body_radius_not_at_the_fin_tips() {
    // The fin trailing edges are flush with the base and belong to the flat base face, whose extent reaches the fin tips
    // (45 mm); the fairing cone must start just inside the body base radius (15 mm).
    let raw: Vec<Triangle> =
        geom::stl::read_stl(&examples().join("basic_finner/basic_finner.stl")).unwrap().into_iter().map(|t| t.map(|v| v * 0.001)).collect();
    let g = extract(&raw, &ExtractOptions::default()).unwrap();
    let dir = tmp("finner_fairing");
    let opt =
        CfdOptions { step_file: examples().join("basic_finner/basic_finner.step"), wall_size: 0.004, fin_size: cfd::FinSize::Size(0.002), ..step_options() };
    let m = cfd::mesh_only(&g, &opt, &aero::AeroOptions::default(), &dir, &budget(), Some(&raw)).unwrap();
    let info = m.step.as_ref().unwrap();
    let f = info.fairing.as_ref().unwrap();
    let (r, extent) = (f["radius"].as_f64().unwrap(), f["base_face_extent"].as_f64().unwrap());
    // 98 % of the circular body edge of the CAD base (15 mm).
    assert!((r - 0.98 * 0.015).abs() < 1e-6, "{f}");
    assert!(extent > 0.044, "the base face includes the fin trailing edges: {f}");
    assert!(m.stats.cells > 10_000, "{:?}", m.stats);
    let _ = std::fs::remove_dir_all(&dir);
}

/// The Basic Finner (STEP wall, 1.5 mm, y+ 1) as a RANS run of `machs`.
fn finner_rans(machs: &[f64]) -> CfdOptions {
    CfdOptions {
        surface: SurfaceKind::Step,
        step_file: examples().join("basic_finner/basic_finner.step"),
        model: FlowModel::Rans,
        base_treatment: None,
        machs: machs.to_vec(),
        alphas_deg: vec![0.0, 2.0],
        alpha_mode: cfd::AlphaMode::Single,
        wall_size: 0.0015,
        ranks_per_case: 4,
        parallel_cases: 1,
        ..Default::default()
    }
}

#[test]
#[ignore = "needs gmsh (IGNISYEET_CFD_PREFIX); about 4 minutes"]
fn the_rans_mesh_of_a_mach_number_is_the_same_alone_and_among_other_mach_numbers() {
    let raw: Vec<Triangle> =
        geom::stl::read_stl(&examples().join("basic_finner/basic_finner.stl")).unwrap().into_iter().map(|t| t.map(|v| v * 0.001)).collect();
    let g = extract(&raw, &ExtractOptions::default()).unwrap();
    let aero = aero::AeroOptions::default();
    let atm = aero.atmosphere.at(aero.reference_altitude);
    let (alone_dir, three_dir) = (tmp("mach_alone"), tmp("mach_three"));
    let (alone, ropt) = cfd::run_meshes(&g, &finner_rans(&[1.832]), &aero, &alone_dir, &budget(), Some(&raw)).unwrap();
    let (three, _) = cfd::run_meshes(&g, &finner_rans(&[1.832, 2.375, 3.147]), &aero, &three_dir, &budget(), Some(&raw)).unwrap();
    assert_eq!((alone.len(), three.len()), (1, 3));
    for m in alone.iter().chain(&three) {
        eprintln!(
            "M {:?}: {} cells, {} nodes, {} layers, first height {:.3e} m, hash {}",
            m.mach, m.stats.cells, m.stats.nodes, m.stats.bl_layers, m.stats.bl_first_height, m.hash
        );
    }
    let (a, b) = (&alone[0], &three[0]);
    assert_eq!((a.mach, b.mach), (Some(1.832), Some(1.832)));
    // The same mesh hash, the same mesh file and the same statistics for M 1.832, whichever Mach numbers the run holds.
    assert_eq!(a.hash, b.hash);
    assert!(std::fs::read(&a.su2).unwrap() == std::fs::read(&b.su2).unwrap(), "mesh.su2 differs");
    assert_eq!((a.stats.nodes, a.stats.cells, a.stats.bl_layers), (b.stats.nodes, b.stats.cells, b.stats.bl_layers));
    assert_eq!((a.stats.bl_first_height, a.stats.quality_sicn_min, &a.stats.by_type), (b.stats.bl_first_height, b.stats.quality_sicn_min, &b.stats.by_type));
    let work = |d: &Path| cfd::work_dir(&finner_rans(&[1.832]), d);
    let params = |m: &cfd::mesh::MeshResult, d: &Path| {
        std::fs::read_to_string(m.su2.with_file_name("params.json")).unwrap().replace(work(d).to_str().unwrap(), "<work>")
    };
    assert_eq!(params(a, &alone_dir), params(b, &three_dir), "params.json differs");
    // The SU2 input of the cases of M 1.832, apart from the paths.
    let spec = cfd::case::CaseSpec::new(1.832, 2.0);
    let input = |m: &cfd::mesh::MeshResult, d: &Path| {
        let files = cfd::su2cfg::CaseFiles {
            mesh: m.su2.display().to_string(),
            restart_from: None,
            stage: cfd::su2cfg::Stage::Final,
            conservative: false,
            reduced_turb_cfl: false,
        };
        cfd::su2cfg::su2_config_case(&ropt, &spec, &cfd::ref_dims(&g), &atm, &files).replace(work(d).to_str().unwrap(), "<work>")
    };
    assert_eq!(input(a, &alone_dir), input(b, &three_dir), "case.cfg differs");
    // The other Mach numbers of the run have meshes of their own: the first layer is thinner at the higher Mach number.
    assert!(three[1].hash != b.hash && three[2].hash != three[1].hash);
    assert!(three[0].stats.bl_first_height > three[1].stats.bl_first_height && three[1].stats.bl_first_height > three[2].stats.bl_first_height);
    // A mesh made in a run of three is found by a run of that Mach number alone.
    let again = cfd::mesh_for_mach(&g, &finner_rans(&[2.375]), &aero, &three_dir, &budget(), Some(&raw), 2.375).unwrap();
    assert!(again.cached && again.hash == three[1].hash, "cached {} hash {} vs {}", again.cached, again.hash, three[1].hash);
}

/// The Basic Finner STL in metres times `scale`, and its geometry.
fn finner_scaled(scale: f64) -> (Vec<Triangle>, geom::Geometry) {
    let raw: Vec<Triangle> =
        geom::stl::read_stl(&examples().join("basic_finner/basic_finner.stl")).unwrap().into_iter().map(|t| t.map(|v| v * (0.001 * scale))).collect();
    let g = extract(&raw, &ExtractOptions::default()).unwrap();
    (raw, g)
}

/// The fin tip faces of the prepared shape of `opt` (prepare stage only).
fn tip_selection(opt: &CfdOptions, g: &geom::Geometry, raw: &[Triangle], dir: &Path) -> cfd::tip_edges::Selection {
    let (reg, _) = cfd::step_mesh::check_step(opt, g, raw, dir).unwrap();
    assert!(reg.ok(), "{}", reg.summary());
    let report: cfd::step_mesh::StepReport = serde_json::from_str(&std::fs::read_to_string(dir.join("mesh/step_report.json")).unwrap()).unwrap();
    cfd::tip_edges::select(&report.faces, g.fins.as_ref(), opt.wall_size)
}

#[test]
#[ignore = "needs gmsh (IGNISYEET_CFD_PREFIX)"]
fn the_tip_faces_of_the_basic_finner_are_its_four_flat_tip_faces_at_any_scale_and_the_sample_rocket_has_its_four() {
    let dir = tmp("tips");
    let (raw, g) = finner_scaled(1.0);
    let faces = match tip_selection(&finner_rans(&[2.375]), &g, &raw, &dir.join("m")) {
        cfd::tip_edges::Selection::Faces(f) => f,
        s => panic!("{s:?}"),
    };
    // One flat tip face per fin, at the tip radius 45 mm, facing radially outward, 30 mm along the axis, 1.26 mm wide.
    assert_eq!(faces.len(), 4, "{faces:?}");
    for f in &faces {
        let r = f.point[1].hypot(f.point[2]);
        assert!((r - 0.045).abs() < 1e-5 && (f.bbox[3] - f.bbox[0] - 0.03).abs() < 1e-4 && (f.width - 1.2614e-3).abs() < 1e-6, "{f:?}");
        assert!(((f.normal[1] * f.point[1] + f.normal[2] * f.point[2]) / r).abs() > 0.9999, "{f:?}");
    }
    let tags: Vec<i64> = faces.iter().map(|f| f.tag).collect();
    // The same CAD ten times as large (the file read in centimetres, the STL scaled with it) and the wall size with it: the
    // same faces, scaled, and an edge size ten times as large.
    let (raw10, g10) = finner_scaled(10.0);
    let opt10 = CfdOptions { step_unit: StepUnit::Cm, wall_size: 0.015, ..finner_rans(&[2.375]) };
    match tip_selection(&opt10, &g10, &raw10, &dir.join("m10")) {
        cfd::tip_edges::Selection::Faces(f) => {
            assert_eq!(f.iter().map(|f| f.tag).collect::<Vec<_>>(), tags);
            for (a, b) in f.iter().zip(&faces) {
                assert!((a.width / b.width - 10.0).abs() < 1e-6 && (a.point[1].hypot(a.point[2]) / b.point[1].hypot(b.point[2]) - 10.0).abs() < 1e-6);
            }
        }
        s => panic!("{s:?}"),
    }
    assert!((cfd::tip_edges::tip_size(opt10.level_wall_size()) / cfd::tip_edges::tip_size(0.0015) - 10.0).abs() < 1e-9);
    // The sample rocket (lens fins 4 mm thick, RANS wall 5 mm): the four planar lens caps at the tip radius 150 mm; not the
    // flange faces of the rail buttons (facing radially outward too, at 56 mm), nor the lug.
    let (raw, g) = sample_stl();
    let opt = CfdOptions { model: FlowModel::Rans, base_treatment: None, ..step_options() };
    // The fixture and its symmetric copy without the lug and the buttons have the same lens caps.
    for (name, file) in [("sample", examples().join("sample_rocket.step")), ("symmetric", symmetric_step(&dir.join("cad")))] {
        match tip_selection(&CfdOptions { step_file: file, ..opt.clone() }, &g, &raw, &dir.join(name)) {
            cfd::tip_edges::Selection::Faces(f) => {
                assert_eq!(f.len(), 4, "{name}: {f:?}");
                assert!(f.iter().all(|f| (f.point[1].hypot(f.point[2]) - 0.15).abs() < 1e-3 && f.width < 0.003), "{name}: {f:?}");
            }
            s => panic!("{name}: {s:?}"),
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
#[ignore = "needs gmsh (IGNISYEET_CFD_PREFIX); about 4 minutes"]
fn the_rans_mesh_of_the_basic_finner_refines_the_tip_edges_and_false_gives_the_unrefined_mesh() {
    let (raw, g) = finner_scaled(1.0);
    let aero = aero::AeroOptions::default();
    let dir = tmp("tip_mesh");
    let on = cfd::mesh_for_mach(&g, &finner_rans(&[2.375]), &aero, &dir.join("on"), &budget(), Some(&raw), 2.375).unwrap();
    let t = on.stats.tip_refinement.clone().expect("a record of the refinement");
    eprintln!("{}", t.summary());
    assert!(t.applied(), "{}", t.summary());
    assert_eq!((t.tip_faces, t.faces_meshed, t.curves, t.size), (4, 3, 12, Some(0.00014)));
    let r = t.rule.clone().unwrap();
    assert!(
        r.top_ratio_p99 <= 20.28
            && r.top_faces_above_10 as f64 <= 0.0165 * r.top_faces as f64
            && r.sicn_min_tips.is_some_and(|s| s >= cfd::tip_edges::RULE_SICN_FLOOR),
        "{r:?}"
    );
    assert!(on.stats.cells > 2_000_000 && on.stats.cells < 2_500_000, "{}", on.stats.cells);
    let params = std::fs::read_to_string(on.su2.with_file_name("params.json")).unwrap();
    assert!(params.contains("\"tip_refine\""));
    // Again: the refined mesh is found under the hash of the request.
    let again = cfd::mesh_for_mach(&g, &finner_rans(&[2.375]), &aero, &dir.join("on"), &budget(), Some(&raw), 2.375).unwrap();
    assert!(again.cached && again.hash == on.hash && again.stats.tip_refinement.as_ref().is_some_and(|t| t.applied()));
    // `false`: the unrefined mesh with the parameters and the script of a configuration without the key.
    let off_opt = CfdOptions { tip_refinement: Some(false), ..finner_rans(&[2.375]) };
    let off = cfd::mesh_for_mach(&g, &off_opt, &aero, &dir.join("off"), &budget(), Some(&raw), 2.375).unwrap();
    assert!(off.stats.tip_refinement.is_none() && off.stats.cells < 1_400_000, "{:?}", off.stats.tip_refinement);
    assert!(!std::fs::read_to_string(off.su2.with_file_name("params.json")).unwrap().contains("tip_refine"));
    assert_eq!(std::fs::read_to_string(off.su2.with_file_name("mesh_step.py")).unwrap(), cfd::step_mesh::SCRIPT);
    assert_ne!(off.hash, on.hash);
    let _ = std::fs::remove_dir_all(&dir);
}

/// A slender rocket in metres: tangent ogive of 0.28 m, tube of 2.4 m to the base, outside radius 70.5 mm, four flat plates
/// of 2 mm (200 mm root, 100 mm tip, 90 mm span, 75 mm sweep) whose root trailing edge is flush with the base.
fn thin_finned_rocket() -> (Vec<Triangle>, geom::Geometry) {
    let (r, l_nose, l_total, n) = (0.0705_f64, 0.28_f64, 2.4_f64, 96_usize);
    let rho = (r * r + l_nose * l_nose) / (2.0 * r);
    let at = |x: f64, ang: f64| -> Vec3 {
        let rr = if x < l_nose { (rho * rho - (l_nose - x).powi(2)).sqrt() + r - rho } else { r };
        Vec3::new(rr * ang.cos(), rr * ang.sin(), l_total - x)
    };
    let mut tris: Vec<Triangle> = Vec::new();
    let xs: Vec<f64> = (0..=60).map(|i| l_nose * i as f64 / 60.0).chain([l_total * 0.5, l_total]).collect();
    for w in xs.windows(2) {
        for j in 0..n {
            let (a0, a1) = (std::f64::consts::TAU * j as f64 / n as f64, std::f64::consts::TAU * (j + 1) as f64 / n as f64);
            let (p, q, u, v) = (at(w[0], a0), at(w[0], a1), at(w[1], a1), at(w[1], a0));
            if w[0] > 0.0 {
                tris.push([p, q, u]);
            }
            tris.push([p, u, v]);
        }
    }
    let tip = Vec3::new(0.0, 0.0, l_total);
    for j in 0..n {
        let (a0, a1) = (std::f64::consts::TAU * j as f64 / n as f64, std::f64::consts::TAU * (j + 1) as f64 / n as f64);
        tris.push([tip, at(xs[1], a0), at(xs[1], a1)]);
        let c = Vec3::new(0.0, 0.0, 0.0);
        tris.push([c, at(l_total, a1), at(l_total, a0)]);
    }
    for k in 0..4 {
        let a = k as f64 * std::f64::consts::FRAC_PI_2;
        let p = |rad: f64, t: f64, x: f64| Vec3::new(rad * a.cos() - t * a.sin(), rad * a.sin() + t * a.cos(), l_total - x);
        let poly = [(0.0700, 2.2000), (0.1605, 2.2750), (0.1605, 2.3750), (0.0700, 2.4000)];
        let v: Vec<Vec3> = [-0.001, 0.001].iter().flat_map(|&t| poly.iter().map(move |&(rad, x)| (rad, t, x))).map(|(rad, t, x)| p(rad, t, x)).collect();
        let quad = |a: usize, b: usize, c: usize, d: usize, tris: &mut Vec<Triangle>| {
            tris.push([v[a], v[b], v[c]]);
            tris.push([v[a], v[c], v[d]]);
        };
        quad(0, 3, 2, 1, &mut tris);
        quad(4, 5, 6, 7, &mut tris);
        for i in 0..4 {
            let j = (i + 1) % 4;
            quad(i, j, j + 4, i + 4, &mut tris);
        }
    }
    let g = extract(&tris, &ExtractOptions::default()).unwrap();
    (tris, g)
}

#[test]
#[ignore = "needs gmsh (IGNISYEET_CFD_PREFIX); about 1 minute"]
fn the_rans_mesh_of_a_slender_rocket_with_thin_fins_keeps_the_blunt_edge_faces() {
    // The blunt edge of a fin is a face about 4 % of the fin thickness wide: 0.08 mm for 2 mm plates. It must not be taken
    // for the cut of the half model (a face within 1e-4 of the length of the plane y = 0), or the wall has an open edge.
    let (raw, g) = thin_finned_rocket();
    let f = g.fins.as_ref().unwrap();
    assert!((f.thickness - 0.002).abs() < 1e-4 && f.count == 4, "{f:?}");
    assert!(0.0392 * f.thickness < 1e-4 * g.length, "the fin edge face must be thinner than 1e-4 of the length for this test to test anything");
    let dir = tmp("thin_fins");
    let opt = CfdOptions { ranks_per_case: 4, parallel_cases: 1, alphas_deg: vec![0.0, 4.0], machs: vec![0.3], ..CfdOptions::rans() };
    let m = cfd::mesh_for_mach(&g, &opt, &aero::AeroOptions::default(), &dir, &budget(), Some(&raw), 0.3).unwrap();
    assert!(m.stats.nodes > 100_000 && m.stats.bl_layers > 10, "{:?}", m.stats);
    let _ = std::fs::remove_dir_all(&dir);
}
