// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! `ignisyeet cfd-gci` end to end on synthetic output directories of `ignisyeet aero` (a fake `cfd_cases.csv`,
//! `cfd_report.json`, `aero_table.json`, `cfd/mesh/{mesh_stats,params}.json` and per case `done.json` and `case.cfg`, with the
//! layout and the keys the CFD path writes). The values follow exact power laws of order 2 in the cell size, so the GCI is known.

#[path = "../../../testutil/tmp.rs"]
mod test_tmp;

use serde_json::{json, Value};
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use test_tmp::TempDir;

/// What a level of the synthetic family is made of.
#[derive(Clone)]
struct Spec {
    size_factor: f64,
    cells: u64,
    /// `convergence` column of the case at M 2, alpha 4.
    convergence_a4: &'static str,
    far_field_radius: f64,
    family_hash: Option<&'static str>,
    with_size_factor: bool,
    mach_cfg: &'static str,
    /// RANS: per-marker axial coefficients, wall part in the table, and the slope and centre of pressure per Mach number.
    rans: bool,
    /// The case at M 2, alpha 4 failed on this level: no result, no values.
    failed_a4: bool,
    /// RANS: the cases left no `history.csv` (a work directory cleaned up).
    no_history: bool,
    /// One mesh per Mach number (`cfd/mesh-M2.000`, `mach_meshes` in the report); the top-level `mesh_stats` of the report then
    /// describes a mesh that is not similar to the others on purpose.
    per_mach: bool,
}

fn spec(i: i32) -> Spec {
    // size factors 0.5, 0.7, 0.98 (ratio 1.4), cells falling by 1.4^3
    let sf = 0.5 * 1.4f64.powi(i);
    Spec {
        size_factor: sf,
        cells: (2.0e6 / 1.4f64.powi(3 * i)).round() as u64,
        convergence_a4: "converged",
        far_field_radius: 6.0,
        family_hash: Some("00aa11bb22cc33dd"),
        with_size_factor: true,
        mach_cfg: "MACH_NUMBER= 2.000000",
        rans: false,
        failed_a4: false,
        no_history: false,
        per_mach: false,
    }
}

thread_local! {
    /// The order of the power laws of the quantities of the thread's test.
    static ORDER: std::cell::Cell<f64> = const { std::cell::Cell::new(2.0) };
    /// Added to the value of the middle level (size factor 0.7), in units of c: a sequence that goes up and down.
    static BUMP: std::cell::Cell<f64> = const { std::cell::Cell::new(0.0) };
}

/// Quantity f = f0 + c h^p with h the size factor (p = 2 unless the test sets another order).
fn law(f0: f64, c: f64, h: f64) -> f64 {
    let bump = if (h - 0.7).abs() < 1e-9 { BUMP.get() * c } else { 0.0 };
    f0 + c * h.powf(ORDER.get()) + bump
}

fn classification(cfz: f64, cfx: f64, xcp: f64, rel: f64) -> Value {
    json!({
        "status": "converged", "reason": "", "rows_judged": 300, "window": 60, "horizon": 120,
        "coefficients": [
            {"name": "CFx", "mean": cfx, "uncertainty": rel * cfx.abs()},
            {"name": "CFz", "mean": cfz, "uncertainty": rel * cfz.abs()},
            {"name": "xcp", "mean": xcp / 0.03, "uncertainty": rel * xcp / 0.03}
        ]
    })
}

fn write(path: &Path, text: impl AsRef<[u8]>) {
    std::fs::create_dir_all(path.parent().unwrap()).unwrap();
    std::fs::write(path, text).unwrap();
}

/// Builds the output directory of one level.
fn level_dir(root: &Path, name: &str, s: &Spec) -> PathBuf {
    let dir = root.join(name);
    let h = s.size_factor;
    // the cases: M 2 alpha 0 (the axial force only) and M 2 alpha 4
    let (cn, ca4, ca0, xcp, mom) = (law(0.50, 0.04, h), law(0.30, 0.02, h), law(0.28, 0.03, h), law(0.20, 0.01, h), law(0.10, 0.005, h));
    let mut csv = String::from(
        "mach,alpha_deg,status,iterations,residual_first,residual_last,cn_raw,ca_cfd,nose_moment_raw,xcp_raw_m,cn,nose_moment,xcp_m,wall_seconds,warm_start,beta_deg,roll_hat,cx,cy,cz,cl,cm,cn_yaw,residual_reference,residual_drop,rans_verdict,convergence,worst_equation,worst_equation_drop,coefficient_half_range_max\n",
    );
    csv += &format!("2,0,converged,300,-1,-8,0,{ca0:e},0,,,,,10,false,0,0,,,,,,,,,,converged,rms[Rho],6,1e-6\n");
    if s.failed_a4 {
        csv += "2,4,failed,0,,,,,,,,,,10,true,0,0,,,,,,,,,,diverged,rms[Rho],0,\n";
    } else {
        csv += &format!(
            "2,4,{},300,-1,-8,{cn:e},{ca4:e},{mom:e},{xcp:e},,,,10,true,0,0,,,,,,,,,,{},rms[Rho],6,1e-6\n",
            if s.convergence_a4 == "converged" { "converged" } else { "unconverged" },
            s.convergence_a4
        );
    }
    csv += "2,4,combined,,,,,3.0e-1,,,5.0e-1,1.0e-1,2.0e-1,,,,,,,,,,,,,,,,,\n";
    write(&dir.join("cfd_cases.csv"), csv);
    let bands = |m: [f64; 3]| {
        json!([
            {"name": "0.01L", "from_m": 0.0, "to_m": 0.003, "cells": 1000, "median_m": m[0] * h, "p90_m": 2.0 * m[0] * h},
            {"name": "0.01L..0.1L", "from_m": 0.003, "to_m": 0.03, "cells": 500, "median_m": m[1] * h, "p90_m": 2.0 * m[1] * h},
            {"name": "0.1L..L", "from_m": 0.03, "to_m": null, "cells": 100, "median_m": m[2] * h, "p90_m": 2.0 * m[2] * h}
        ])
    };
    let mut stats = json!({"nodes": s.cells / 5, "cells": s.cells, "size_bands": bands([1.0e-3, 6.0e-3, 4.0e-2])});
    if s.with_size_factor {
        stats["size_factor"] = json!(s.size_factor);
    }
    let mut report = json!({"cases": 2, "mesh_cells": s.cells, "mesh_stats": stats, "alpha_mode": "single", "table_kind": "axisymmetric", "domain": "half"});
    if let Some(hash) = s.family_hash {
        report["family_hash"] = json!(hash);
    }
    if s.per_mach {
        report["mach_meshes"] =
            json!([{"mach": 2.0, "mesh_hash": "0123456789abcdef", "nodes": s.cells / 5, "cells": s.cells, "cached": false, "stats": stats}]);
        // the report's own mesh_stats: the mesh of another Mach number, not similar across the levels
        let mut other = json!({"nodes": 10, "cells": 123, "size_bands": [{"name": "0.01L", "from_m": 0.0, "to_m": 0.003, "cells": 1, "median_m": 1.0e-3}]});
        if s.with_size_factor {
            other["size_factor"] = json!(s.size_factor);
        }
        report["mesh_stats"] = other;
        report["mesh_cells"] = json!(123);
    }
    if s.rans {
        let part = |f0: f64, c: f64| law(f0, c, h);
        report["axial_breakdown"] = json!([
            {"mach": 2.0, "alpha_deg": 0.0, "cfd_wall_ca": part(0.27, 0.010), "cfd_base_ca": part(0.37, 0.020), "base_from_cfd": false},
            {"mach": 2.0, "alpha_deg": 4.0, "cfd_wall_ca": part(0.28, 0.010), "cfd_base_ca": part(0.38, 0.020), "base_from_cfd": false}
        ]);
        report["diagnostics"] = json!([{"mach": 2.0, "cna_pitch": law(11.4, 0.5, h), "xcp_pitch": law(0.23, 0.004, h), "cna_yaw": null, "xcp_yaw": null}]);
    }
    write(&dir.join("cfd_report.json"), serde_json::to_string_pretty(&report).unwrap());
    write(&dir.join("aero_table.json"), json!({"ref_area": 7.0e-4, "ref_diameter": 0.03, "length": 0.3, "moment_ref": "nose_tip"}).to_string());
    let work = dir.join("cfd");
    let mesh_dir = if s.per_mach { "mesh-M2" } else { "mesh" };
    write(&work.join(mesh_dir).join("mesh_stats.json"), stats.to_string());
    write(
        &work.join(mesh_dir).join("params.json"),
        json!({"farfield_radius": s.far_field_radius, "center_x": 0.15, "length": 0.3, "domain": "half", "kind": "cad", "symmetry": true}).to_string(),
    );
    for (case, alpha, cls, ca, cn_v, mom_v) in
        [("m2.000_a00.00", 0.0, classification(0.0, ca0, 0.0, 1e-8), ca0, 0.0, 0.0), ("m2.000_a04.00", 4.0, classification(cn, ca4, xcp, 1e-8), ca4, cn, mom)]
    {
        let mut done = json!({
            "input_hash": "x", "mach": 2.0, "alpha_deg": alpha, "coeffs": {"cn": cn_v, "ca": ca, "mom": mom_v},
            "iterations": 300, "converged": true, "residual_first": -1.0, "residual_last": -8.0, "wall_seconds": 10.0,
            "convergence": cls
        });
        if s.rans && !s.no_history {
            // the history of the case: the force on each marker (the monitored total is their sum), constant to 1e-9
            let (wall, base) = if alpha == 0.0 { (law(0.27, 0.010, h), law(0.37, 0.020, h)) } else { (law(0.28, 0.010, h), law(0.38, 0.020, h)) };
            let mut hist = String::from("\"Inner_Iter\",\"CFx\",\"CFx(wall)\",\"CFx(base)\"\n");
            for i in 0..300 {
                let n = 1e-9 * (i as f64 * 0.7).sin();
                hist += &format!("\"{i}\",{:e},{:e},{:e}\n", wall + base + 2.0 * n, wall + n, base + n);
            }
            write(&work.join(case).join("history.csv"), hist);
        }
        if s.rans {
            done["axial"] = json!({"wall_cfx": ca, "base_cfx": 0.37, "base_in_cfx": false, "markers_missing": false});
        }
        if !(s.failed_a4 && alpha == 4.0) {
            write(&work.join(case).join("done.json"), done.to_string());
        }
        write(
            &work.join(case).join("case.cfg"),
            format!(
                "SOLVER= EULER\n{}\nAOA= {alpha:.6}\nRESTART_SOL= {}\nMESH_FILENAME= ../mesh/mesh.su2\nITER= 3000\n",
                s.mach_cfg,
                if alpha == 0.0 { "NO" } else { "YES" }
            ),
        );
    }
    dir
}

fn run(args: &[&Path]) -> Output {
    run_with(args, &[])
}

fn run_with(dirs: &[&Path], extra: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_ignisyeet")).arg("cfd-gci").args(dirs).args(extra).output().unwrap()
}

fn text(o: &Output) -> (String, String) {
    (String::from_utf8_lossy(&o.stdout).into_owned(), String::from_utf8_lossy(&o.stderr).into_owned())
}

fn family(root: &Path, tweak: impl Fn(i32, &mut Spec)) -> Vec<PathBuf> {
    (0..3)
        .map(|i| {
            let mut s = spec(i);
            tweak(i, &mut s);
            level_dir(root, &format!("level{}", i + 1), &s)
        })
        .collect()
}

fn results(json: &Value) -> Vec<&Value> {
    json["results"].as_array().unwrap().iter().collect()
}

fn find<'a>(json: &'a Value, quantity: &str, case_has: &str) -> &'a Value {
    results(json)
        .into_iter()
        .find(|r| r["quantity"] == quantity && r["case"].as_str().unwrap().contains(case_has))
        .unwrap_or_else(|| panic!("no result {quantity} {case_has}"))
}

#[test]
fn a_similar_converged_family_gets_a_gci_for_every_quantity() {
    let td = TempDir::new("gci_ok");
    let dirs = family(&td, |_, _| {});
    let (csv, js) = (td.join("gci.csv"), td.join("gci.json"));
    // the levels in the order coarse, fine, medium
    let o = run_with(&[&dirs[2], &dirs[0], &dirs[1]], &["--out", csv.to_str().unwrap(), "--json", js.to_str().unwrap()]);
    let (out, err) = text(&o);
    assert_eq!(o.status.code(), Some(0), "stdout:\n{out}\nstderr:\n{err}");
    // the levels are ordered by size_factor, finest first
    let pos = |needle: &str| out.find(needle).unwrap_or_else(|| panic!("{needle} not in\n{out}"));
    assert!(pos("L1  size_factor 0.5") < pos("L2  size_factor 0.7") && pos("L2  size_factor 0.7") < pos("L3  size_factor 0.98"), "{out}");
    assert!(out.contains("level1") && out.contains("5 of 5 quantities computed."), "{out}");
    assert!(
        out.contains("The GCI is a conditional estimate of the discretisation error under the gates G1-G7 listed here, not a bound on the error."),
        "{out}"
    );
    // three levels: the asymptotic range was not tested, and it is said
    assert!(out.contains("computed (asymptotic range not tested)"), "{out}");
    assert!(out.contains("warning[IY-F543]"), "{out}");
    // the ratio 1.4 is above the 1.3 of Celik et al.: no warning on it
    assert!(!out.contains("IY-F540"), "{out}");
    let j: Value = serde_json::from_str(&std::fs::read_to_string(&js).unwrap()).unwrap();
    assert_eq!(j["summary"]["quantities"], 5);
    assert_eq!(j["summary"]["all_computed"], true);
    assert_eq!(j["tool"], "ignisyeet cfd-gci");
    assert!(j["statement"].as_str().unwrap().contains("not a bound"));
    // cn at M 2 alpha 4: f = 0.5 + 0.04 h^2 -> p = 2, f_ext = 0.5, GCI = 1.25 |eps21| / (f1 (r^2 - 1))
    let r = find(&j, "cn", "alpha 4");
    assert_eq!(r["computed"], true, "{r}");
    assert!((r["nominal"]["p"].as_f64().unwrap() - 2.0).abs() < 1e-9);
    assert!((r["measured"]["p"].as_f64().unwrap() - 2.0).abs() < 1e-3, "{}", r["measured"]);
    assert!((r["nominal"]["f_ext"].as_f64().unwrap() - 0.5).abs() < 1e-9);
    let (f1, f2) = (0.5 + 0.04 * 0.25, 0.5 + 0.04 * 0.49);
    let expect = 1.25 * (f2 - f1) / f1 / (1.4f64.powi(2) - 1.0);
    assert!((r["gci_fine"].as_f64().unwrap() - expect).abs() < 1e-3 * expect, "{} against {expect}", r["gci_fine"]);
    assert_eq!(r["levels"].as_array().unwrap().len(), 3);
    for g in r["gates"].as_array().unwrap() {
        let want = if g["gate"] == "G7" { "not_tested" } else { "pass" };
        assert_eq!(g["verdict"], want, "{g}");
    }
    // the axial force at alpha 0 and no cn, nose_moment, xcp there (zero by symmetry)
    assert!(results(&j).iter().any(|r| r["quantity"] == "ca_cfd" && r["case"].as_str().unwrap().contains("alpha 0")));
    assert!(!results(&j).iter().any(|r| r["quantity"] != "ca_cfd" && r["case"].as_str().unwrap().contains("alpha 0")));
    // the family-level gates are in the JSON
    assert_eq!(j["gates"]["levels"]["verdict"], "pass");
    assert_eq!(j["meshes"][0]["triplets"][0]["gates"].as_array().unwrap().len(), 3);
    assert!(j["meshes"][0]["mach"].is_null() && j["meshes"].as_array().unwrap().len() == 1);
    // the CSV: one row per quantity and triplet with a verdict per gate
    let rows = std::fs::read_to_string(&csv).unwrap();
    let mut lines = rows.lines();
    let head: Vec<&str> = lines.next().unwrap().split(',').collect();
    for col in ["quantity", "f1", "p_nominal", "p_measured", "gci_fine_pct_nominal", "gci_fine_pct", "g1_levels", "g5_monotone", "g7_asymptotic", "result"] {
        assert!(head.contains(&col), "{col} in {head:?}");
    }
    assert_eq!(lines.count(), 5);
    let cn_row = rows.lines().find(|l| l.starts_with("cn,")).unwrap();
    assert!(cn_row.contains(",pass,") && cn_row.contains(",not_tested,") && cn_row.ends_with(",asymptotic range not tested,\"G1 pass: nominal r21 1.400, nominal r32 1.400, measured r21 1.400, measured r32 1.400 | G2 pass: the configuration hash without size_factor agrees; 2 cases | G3 pass: measured and nominal ratios agree and 6 band comparisons are within 5.0 %; largest deviation 0.0 % (band 0.01L between level1 and level2) | G4 pass: all cases converged; iterative uncertainties 4.38e-9, 4.53e-9, 5.00e-9 against differences 9.60e-3, 1.88e-2 | G5 pass: monotone convergence, R = eps21/eps32 = 0.5102 | G6 pass: p = 2.000 (nominal), p = 2.000 (measured) | G7 not_tested: the asymptotic range needs at least 4 levels; with 3 the ratio GCI_32/(r21^p GCI_21) is 1 by construction\",") || cn_row.contains("G7 not_tested"), "{cn_row}");
}

#[test]
fn a_case_that_is_not_converged_is_reported_with_its_gate_and_exits_with_status_3() {
    let td = TempDir::new("gci_stalled");
    let dirs = family(&td, |i, s| {
        if i == 1 {
            s.convergence_a4 = "stalled";
        }
    });
    let js = td.join("gci.json");
    let o = run_with(&dirs.iter().map(|d| d.as_path()).collect::<Vec<_>>(), &["--json", js.to_str().unwrap()]);
    let (out, err) = text(&o);
    assert_eq!(o.status.code(), Some(3), "stdout:\n{out}\nstderr:\n{err}");
    assert!(err.contains("INCOMPLETE RESULTS: [IY-O048]") && err.contains("(exit status 3)"), "{err}");
    assert!(out.contains("not computed: G4 iterative (not_converged)"), "{out}");
    assert!(out.contains("level 2 is stalled, not converged"), "{out}");
    let j: Value = serde_json::from_str(&std::fs::read_to_string(&js).unwrap()).unwrap();
    assert_eq!(j["summary"]["not_computed"], 4);
    // the axial force at alpha 0 does not depend on the case that stalled
    assert_eq!(find(&j, "ca_cfd", "alpha 0")["computed"], true);
    let cn = find(&j, "cn", "alpha 4");
    assert_eq!(cn["computed"], false);
    assert!(cn["gci_fine"].is_null() && cn["nominal"].get("gci_fine").is_none(), "no GCI is given for a quantity that was not computed: {cn}");
    assert!(cn["result"].as_str().unwrap().starts_with("not computed: G4"));
}

#[test]
fn another_far_field_is_a_different_problem() {
    let td = TempDir::new("gci_farfield");
    let dirs = family(&td, |i, s| {
        if i == 2 {
            s.far_field_radius = 9.0;
        }
    });
    let o = run(&dirs.iter().map(|d| d.as_path()).collect::<Vec<_>>());
    let (out, _) = text(&o);
    assert_eq!(o.status.code(), Some(3), "{out}");
    assert!(out.contains("G2 same_problem") && out.contains("far field"), "{out}");
    assert!(out.contains("0 of 5 quantities computed."), "{out}");
}

#[test]
fn another_configuration_hash_is_a_different_problem_and_a_missing_one_falls_back() {
    let td = TempDir::new("gci_hash");
    let dirs = family(&td, |i, s| {
        if i == 0 {
            s.family_hash = Some("ffffffffffffffff");
        }
    });
    let o = run(&dirs.iter().map(|d| d.as_path()).collect::<Vec<_>>());
    let (out, _) = text(&o);
    assert_eq!(o.status.code(), Some(3), "{out}");
    assert!(out.contains("not computed: G2 same_problem (different_problem)"), "{out}");
    // without a hash in any level the case set, the far field, the solver settings and the descriptors decide
    let td2 = TempDir::new("gci_nohash");
    let dirs = family(&td2, |_, s| s.family_hash = None);
    let o = run(&dirs.iter().map(|d| d.as_path()).collect::<Vec<_>>());
    let (out, err) = text(&o);
    assert_eq!(o.status.code(), Some(0), "{out}\n{err}");
    assert!(out.contains("no configuration hash recorded"), "{out}");
    // ... and another solver setting is found in the SU2 configuration
    let td3 = TempDir::new("gci_cfg");
    let dirs = family(&td3, |i, s| {
        s.family_hash = None;
        if i == 1 {
            s.mach_cfg = "MACH_NUMBER= 2.100000";
        }
    });
    let o = run(&dirs.iter().map(|d| d.as_path()).collect::<Vec<_>>());
    let (out, _) = text(&o);
    assert_eq!(o.status.code(), Some(3), "{out}");
    assert!(out.contains("the solver settings of") && out.contains("differs"), "{out}");
    // with a configuration hash that agrees, the SU2 configuration of a case is not compared (how a case ran is G4's)
    let td4 = TempDir::new("gci_cfg_hash");
    let dirs = family(&td4, |i, s| {
        if i == 1 {
            s.mach_cfg = "MACH_NUMBER= 2.100000";
        }
    });
    let o = run(&dirs.iter().map(|d| d.as_path()).collect::<Vec<_>>());
    assert_eq!(o.status.code(), Some(0), "{}", text(&o).0);
}

#[test]
fn input_errors_exit_with_status_1_and_a_code() {
    let td = TempDir::new("gci_errors");
    let dirs = family(&td, |_, _| {});
    let paths: Vec<&Path> = dirs.iter().map(|d| d.as_path()).collect();
    // not a CFD output directory
    let empty = td.join("empty");
    std::fs::create_dir_all(&empty).unwrap();
    let o = run(&[paths[0], paths[1], &empty]);
    assert_eq!(o.status.code(), Some(1));
    assert!(text(&o).1.contains("[IY-O044]"), "{}", text(&o).1);
    // a level made before the refinement level was recorded
    let old = TempDir::new("gci_old");
    let old_dir = level_dir(&old, "old", &Spec { with_size_factor: false, ..spec(2) });
    // the mesh directory of the old run has no size_factor either: remove it
    std::fs::remove_file(old_dir.join("cfd").join("mesh").join("mesh_stats.json")).unwrap();
    let o = run(&[paths[0], paths[1], &old_dir]);
    assert_eq!(o.status.code(), Some(1));
    assert!(text(&o).1.contains("[IY-O045]") && text(&o).1.contains("size_factor"), "{}", text(&o).1);
    // a plain `aero` would reuse the cached table and write nothing new: the remedy is a rebuild
    assert!(text(&o).1.contains("rebuild this level with `ignisyeet aero --force`"), "{}", text(&o).1);
    // the same directory twice
    let o = run(&[paths[0], paths[1], paths[0]]);
    assert_eq!(o.status.code(), Some(1));
    assert!(text(&o).1.contains("[IY-O046]"), "{}", text(&o).1);
    // two directories are a usage error
    let o = run(&[paths[0], paths[1]]);
    assert_eq!(o.status.code(), Some(2));
    // a malformed table
    std::fs::write(paths[2].join("cfd_cases.csv"), "mach,alpha_deg\n2,4\n").unwrap();
    let o = run(&paths);
    assert_eq!(o.status.code(), Some(1));
    assert!(text(&o).1.contains("[IY-O047]"), "{}", text(&o).1);
}

#[test]
fn a_ratio_below_1_3_warns() {
    let td = TempDir::new("gci_ratio");
    // size factors 0.5, 0.63, 0.794 (ratio 1.26, the recipe with the cell count doubled per level)
    let dirs: Vec<PathBuf> = (0..3)
        .map(|i| {
            let r = 2f64.powf(1.0 / 3.0);
            let s = Spec { size_factor: 0.5 * r.powi(i), cells: (2.0e6 / 2f64.powi(i)).round() as u64, ..spec(0) };
            level_dir(&td, &format!("l{i}"), &s)
        })
        .collect();
    let o = run(&dirs.iter().map(|d| d.as_path()).collect::<Vec<_>>());
    let (out, err) = text(&o);
    assert_eq!(o.status.code(), Some(0), "{out}\n{err}");
    assert!(out.contains("warning[IY-F540]") && out.contains("1.26"), "{out}");
    // the factors of the recipe in cfd_usage.rst (1, 0.75, 0.5625, and 0.421875 as a fourth level): the nominal ratio of every
    // pair is 4/3. The meshes of a real family have a measured ratio about 1 % below the nominal one (the cell counts grow by
    // 0.99^3 less than the cube of the ratio); with that shortfall the measured ratio is 1.32 and nothing is warned about.
    let td2 = TempDir::new("gci_recipe");
    let measured: f64 = 4.0 / 3.0 * 0.99;
    let dirs: Vec<PathBuf> = [0.421875, 0.5625, 0.75, 1.0]
        .iter()
        .enumerate()
        .map(|(i, &sf)| level_dir(&td2, &format!("l{i}"), &Spec { size_factor: sf, cells: (2.0e6 / measured.powi(3 * i as i32)).round() as u64, ..spec(0) }))
        .collect();
    let o = run(&dirs.iter().map(|d| d.as_path()).collect::<Vec<_>>());
    let (out, err) = text(&o);
    assert_eq!(o.status.code(), Some(0), "{out}\n{err}");
    assert!(!out.contains("IY-F540") && out.contains("nominal 1.333 1.333"), "{out}");
    assert!(out.contains("measured 1.320"), "{out}");
    // the first three levels of the recipe alone
    let o = run(&dirs[1..].iter().map(|d| d.as_path()).collect::<Vec<_>>());
    assert!(!text(&o).0.contains("IY-F540"), "{}", text(&o).0);
}

#[test]
fn rans_axial_parts_the_total_and_the_table_quantities_per_mach() {
    let td = TempDir::new("gci_rans");
    let dirs = family(&td, |_, s| s.rans = true);
    let js = td.join("gci.json");
    let paths: Vec<&Path> = dirs.iter().map(|d| d.as_path()).collect();
    let o = run_with(&paths, &["--json", js.to_str().unwrap()]);
    let (out, err) = text(&o);
    // the wall and base parts have the iterative uncertainty of their own force histories: every quantity is computed
    assert_eq!(o.status.code(), Some(0), "{out}\n{err}");
    let j: Value = serde_json::from_str(&std::fs::read_to_string(&js).unwrap()).unwrap();
    for (q, f0) in [("ca_wall", 0.28), ("ca_base", 0.38), ("ca_total", 0.28 + 0.38)] {
        let r = find(&j, q, "alpha 4");
        assert_eq!(r["computed"], true, "{r}");
        assert!((r["nominal"]["f_ext"].as_f64().unwrap() - f0).abs() < 1e-9, "{q}: {}", r["nominal"]);
        assert!(r["iterative_uncertainty"][0].as_f64().unwrap() > 0.0, "{q}: the uncertainty is known");
    }
    // the axial force the table takes is the wall part; its uncertainty is that of the wall marker, not of the total
    let table_ca = find(&j, "ca_cfd", "alpha 4");
    assert_eq!(table_ca["computed"], true, "{table_ca}");
    let wall = find(&j, "ca_wall", "alpha 4");
    let (u_table, u_wall) = (table_ca["iterative_uncertainty"][0].as_f64().unwrap(), wall["iterative_uncertainty"][0].as_f64().unwrap());
    assert!(u_table > 0.0 && u_wall > 0.0);
    let cna = find(&j, "cna", "M 2");
    assert_eq!(cna["computed"], true, "{cna}");
    assert!((cna["nominal"]["f_ext"].as_f64().unwrap() - 11.4).abs() < 1e-8);
    assert!(cna["case"].as_str().unwrap() == "M 2");
    let xcp0 = find(&j, "xcp_alpha0", "M 2");
    assert_eq!(xcp0["computed"], true, "{xcp0}");
    assert!((xcp0["nominal"]["f_ext"].as_f64().unwrap() - 0.23).abs() < 1e-9);
    // a work directory without the histories: the parts cannot be assessed (not tested, no GCI); the total has its own
    let td3 = TempDir::new("gci_rans_nohistory");
    let dirs = family(&td3, |_, s| {
        s.rans = true;
        s.no_history = true;
    });
    let o = run_with(&dirs.iter().map(|d| d.as_path()).collect::<Vec<_>>(), &["--json", js.to_str().unwrap()]);
    assert_eq!(o.status.code(), Some(3));
    let j: Value = serde_json::from_str(&std::fs::read_to_string(&js).unwrap()).unwrap();
    for q in ["ca_wall", "ca_base", "ca_cfd"] {
        let r = find(&j, q, "alpha 4");
        assert_eq!((r["computed"].clone(), r["gates"][3]["verdict"].clone()), (Value::Bool(false), Value::from("not_tested")), "{r}");
        assert!(r["gates"][3]["detail"].as_str().unwrap().contains("history of the case cannot be read"), "{r}");
    }
    assert_eq!(find(&j, "ca_total", "alpha 4")["computed"], true);
    // the quantities that need the pitch cases are not computed when one of them is not converged
    let td2 = TempDir::new("gci_rans_stalled");
    let dirs = family(&td2, |i, s| {
        s.rans = true;
        if i == 0 {
            s.convergence_a4 = "limit_cycle";
        }
    });
    let o = run_with(&dirs.iter().map(|d| d.as_path()).collect::<Vec<_>>(), &["--json", js.to_str().unwrap()]);
    assert_eq!(o.status.code(), Some(3));
    let j: Value = serde_json::from_str(&std::fs::read_to_string(&js).unwrap()).unwrap();
    let cna = find(&j, "cna", "M 2");
    assert_eq!(cna["computed"], false);
    assert!(cna["result"].as_str().unwrap().starts_with("not computed: G4"), "{cna}");
    assert!(cna["gates"][3]["detail"].as_str().unwrap().contains("limit_cycle"), "{cna}");
}

fn edit_json(path: &Path, f: impl Fn(&mut Value)) {
    let mut v: Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    f(&mut v);
    std::fs::write(path, serde_json::to_string_pretty(&v).unwrap()).unwrap();
}

/// Scales the band medians of a level's mesh of M 2 in the mesh directory and in the report.
fn scale_bands(dir: &Path, factor: f64) {
    let scale = |stats: &mut Value| {
        for b in stats["size_bands"].as_array_mut().unwrap() {
            let m = b["median_m"].as_f64().unwrap();
            b["median_m"] = json!(m * factor);
        }
    };
    edit_json(&dir.join("cfd").join("mesh-M2").join("mesh_stats.json"), scale);
    edit_json(&dir.join("cfd_report.json"), |r| scale(&mut r["mach_meshes"][0]["stats"]));
}

#[test]
fn one_mesh_per_mach_number_is_judged_on_the_mesh_of_its_mach_number() {
    let td = TempDir::new("gci_permach");
    let dirs = family(&td, |_, s| s.per_mach = true);
    let paths: Vec<&Path> = dirs.iter().map(|d| d.as_path()).collect();
    let js = td.join("gci.json");
    // the top-level mesh_stats of the reports is not similar across the levels (and has other cell counts): it is not used
    let o = run_with(&paths, &["--json", js.to_str().unwrap()]);
    let (out, err) = text(&o);
    assert_eq!(o.status.code(), Some(0), "{out}\n{err}");
    assert!(out.contains("1 Mach meshes") && out.contains("mesh of M 2"), "{out}");
    assert!(out.contains("M 2: 1.400 1.400"), "the measured ratio comes from the cells of the mesh of M 2:\n{out}");
    let j: Value = serde_json::from_str(&std::fs::read_to_string(&js).unwrap()).unwrap();
    assert_eq!(j["meshes"][0]["mach"], 2.0);
    let g3 = &find(&j, "cn", "alpha 4")["gates"][2];
    assert_eq!(g3["verdict"], "pass", "{g3}");
    assert!(g3["detail"].as_str().unwrap().starts_with("M 2: "), "{g3}");
    // only the report: no mesh directories
    for d in &dirs {
        std::fs::remove_dir_all(d.join("cfd").join("mesh-M2")).unwrap();
    }
    let o = run_with(&paths, &[]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o).0);
}

/// Sets the fin-tip refinement record of the mesh of M 2 of a level, in the report (`mach_meshes`) and, when `in_file`, in
/// `mesh-M2/mesh_stats.json`; `None` removes it (a level of an older version).
fn set_tip_status(dir: &Path, status: Option<&str>, in_file: bool) {
    let set = |stats: &mut Value| match status {
        Some(s) => stats["tip_refinement"] = json!({"status": s, "tip_faces": 4}),
        None => {
            stats.as_object_mut().unwrap().remove("tip_refinement");
        }
    };
    edit_json(&dir.join("cfd_report.json"), |r| set(&mut r["mach_meshes"][0]["stats"]));
    if in_file {
        edit_json(&dir.join("cfd").join("mesh-M2").join("mesh_stats.json"), set);
    }
}

#[test]
fn levels_with_and_without_the_fin_tip_refinement_are_refused_as_different_problems() {
    let td = TempDir::new("gci_tips");
    let dirs = family(&td, |_, s| s.per_mach = true);
    let paths: Vec<&Path> = dirs.iter().map(|d| d.as_path()).collect();
    // Refined on every level: one problem (the record of the report and of the mesh directory).
    for d in &dirs {
        set_tip_status(d, Some("applied"), true);
    }
    let o = run_with(&paths, &[]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o).0);
    // The fallback on every level: one problem too.
    for d in &dirs {
        set_tip_status(d, Some("fallback"), false);
        set_tip_status(d, None, true);
    }
    let o = run_with(&paths, &[]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o).0);
    // Refined on two levels, the fallback on the middle one: refused (G2), with the warning naming the Mach number.
    set_tip_status(&dirs[0], Some("applied"), true);
    set_tip_status(&dirs[2], Some("applied"), true);
    let o = run_with(&paths, &[]);
    let (out, err) = text(&o);
    assert_eq!(o.status.code(), Some(3), "{out}\n{err}");
    assert!(out.contains("not computed: G2 same_problem (different_problem)"), "{out}");
    assert!(format!("{out}{err}").contains("[IY-F547]") && format!("{out}{err}").contains("M 2:"), "{out}\n{err}");
    // A level of an older version (no record) is a mesh without the refinement: refused against refined levels ...
    set_tip_status(&dirs[1], None, false);
    let o = run_with(&paths, &[]);
    assert_eq!(o.status.code(), Some(3), "{}", text(&o).0);
    // ... and when no level has the record, the levels agree.
    for d in &dirs {
        set_tip_status(d, None, true);
    }
    let o = run_with(&paths, &[]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o).0);
}

/// Sets the near-wake record of the mesh of M 2 of a level in the report (`mach_meshes`); `None` removes it.
fn set_wake_status(dir: &Path, status: Option<&str>) {
    edit_json(&dir.join("cfd_report.json"), |r| {
        let stats = &mut r["mach_meshes"][0]["stats"];
        match status {
            Some(s) => stats["wake_refinement"] = json!({"status": s, "cap": 0.0014}),
            None => {
                stats.as_object_mut().unwrap().remove("wake_refinement");
            }
        }
    });
}

#[test]
fn levels_with_and_without_the_near_wake_box_are_refused_as_different_problems() {
    let td = TempDir::new("gci_wake");
    let dirs = family(&td, |_, s| s.per_mach = true);
    let paths: Vec<&Path> = dirs.iter().map(|d| d.as_path()).collect();
    // The box on every level: one problem.
    for d in &dirs {
        set_wake_status(d, Some("applied"));
    }
    let o = run_with(&paths, &[]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o).0);
    // The box on two levels: refused (G2), with the warning naming the Mach number.
    set_wake_status(&dirs[1], None);
    let o = run_with(&paths, &[]);
    let (out, err) = text(&o);
    assert_eq!(o.status.code(), Some(3), "{out}\n{err}");
    assert!(out.contains("not computed: G2 same_problem (different_problem)"), "{out}");
    assert!(format!("{out}{err}").contains("[IY-F549]") && format!("{out}{err}").contains("M 2:"), "{out}\n{err}");
    // `not_applicable` is a mesh without the box: still refused against the refined levels; on every level it agrees.
    set_wake_status(&dirs[1], Some("not_applicable"));
    assert_eq!(run_with(&paths, &[]).status.code(), Some(3));
    for d in &dirs {
        set_wake_status(d, Some("not_applicable"));
    }
    assert_eq!(run_with(&paths, &[]).status.code(), Some(0));
}

#[test]
fn a_mesh_of_one_mach_number_that_is_not_similar_fails_g3_for_that_mach_number() {
    let td = TempDir::new("gci_permach_bad");
    let dirs = family(&td, |_, s| s.per_mach = true);
    // the coarsest level's mesh is 25 % finer than its size_factor says
    scale_bands(&dirs[2], 0.75);
    let js = td.join("gci.json");
    let o = run_with(&dirs.iter().map(|d| d.as_path()).collect::<Vec<_>>(), &["--json", js.to_str().unwrap()]);
    let (out, _) = text(&o);
    assert_eq!(o.status.code(), Some(3), "{out}");
    assert!(out.contains("not computed: G3 similarity (bands_not_similar)"), "{out}");
    let j: Value = serde_json::from_str(&std::fs::read_to_string(&js).unwrap()).unwrap();
    let g3 = &find(&j, "cn", "alpha 4")["gates"][2];
    assert_eq!(g3["verdict"], "fail");
    assert!(g3["detail"].as_str().unwrap().starts_with("M 2: "), "{g3}");
}

#[test]
fn the_reported_gci_follows_the_conservative_rule_and_the_gci_of_celik_is_beside_it() {
    let td = TempDir::new("gci_rule");
    // first order: the observed order is far from the formal order 2, so the safety factor is 3 and the order the observed one
    ORDER.set(1.0);
    let dirs = family(&td, |_, _| {});
    ORDER.set(2.0);
    let (csv, js) = (td.join("gci.csv"), td.join("gci.json"));
    let o = run_with(&dirs.iter().map(|d| d.as_path()).collect::<Vec<_>>(), &["--out", csv.to_str().unwrap(), "--json", js.to_str().unwrap()]);
    let (out, err) = text(&o);
    assert_eq!(o.status.code(), Some(0), "{out}\n{err}");
    assert!(out.contains("GCI_fine %") && out.contains("GCI_Celik %") && out.contains("Oberkampf and Roy"), "{out}");
    let j: Value = serde_json::from_str(&std::fs::read_to_string(&js).unwrap()).unwrap();
    let r = find(&j, "cn", "alpha 4");
    assert_eq!(r["computed"], true, "{r}");
    let e_a = (0.5 + 0.04 * 0.7 - (0.5 + 0.04 * 0.5)) / (0.5 + 0.04 * 0.5);
    let (celik, roy) = (1.25 * e_a / (1.4 - 1.0), 3.0 * e_a / (1.4 - 1.0));
    assert!((r["nominal"]["p"].as_f64().unwrap() - 1.0).abs() < 1e-9);
    assert_eq!((r["nominal"]["fs"].as_f64().unwrap(), r["nominal"]["p_gci"].as_f64().unwrap()), (3.0, r["nominal"]["p"].as_f64().unwrap()));
    assert!((r["nominal"]["gci_celik"].as_f64().unwrap() - celik).abs() < 1e-9 * celik);
    assert!((r["gci_celik"].as_f64().unwrap() - celik).abs() < 2e-3 * celik, "{} against {celik}", r["gci_celik"]);
    assert!((r["gci_fine"].as_f64().unwrap() - roy).abs() < 2e-3 * roy, "{} against {roy}", r["gci_fine"]);
    assert!(r["gci_fine_percent"].as_f64().unwrap() > 2.0 * r["gci_celik_percent"].as_f64().unwrap());
    let rows = std::fs::read_to_string(&csv).unwrap();
    let head: Vec<&str> = rows.lines().next().unwrap().split(',').collect();
    for col in ["gci_celik_pct_nominal", "fs_nominal", "p_gci_nominal", "gci_fine_pct_nominal", "gci_fine_pct", "gci_celik_pct"] {
        assert!(head.contains(&col), "{col} in {head:?}");
    }
    let cn = rows.lines().find(|l| l.starts_with("cn,")).unwrap().split(',').collect::<Vec<_>>();
    let at = |c: &str| cn[head.iter().position(|h| *h == c).unwrap()].parse::<f64>().unwrap();
    assert!((at("gci_fine_pct") / at("gci_celik_pct") - 3.0 / 1.25).abs() < 1e-6);
}

#[test]
fn an_order_outside_0_5_to_3_is_reported_with_a_warning_and_without_the_gci_of_celik() {
    let td = TempDir::new("gci_g6");
    // an observed order of 0.3: the conservative rule uses p = 0.5 and Fs = 3
    ORDER.set(0.3);
    let dirs = family(&td, |_, _| {});
    ORDER.set(2.0);
    let (csv, js) = (td.join("gci.csv"), td.join("gci.json"));
    let paths: Vec<&Path> = dirs.iter().map(|d| d.as_path()).collect();
    let o = run_with(&paths, &["--out", csv.to_str().unwrap(), "--json", js.to_str().unwrap()]);
    let (out, err) = text(&o);
    assert_eq!(o.status.code(), Some(0), "{out}\n{err}");
    assert!(out.contains("warning[IY-F544]") && out.contains("outside 0.5 to 3; the conservative rule uses p = 0.500, Fs = 3"), "{out}");
    assert!(out.contains("not computed (G6)") && out.contains("5 of 5 quantities computed."), "{out}");
    let j: Value = serde_json::from_str(&std::fs::read_to_string(&js).unwrap()).unwrap();
    let r = find(&j, "cn", "alpha 4");
    assert_eq!(r["computed"], true, "{r}");
    assert!(r["gci_celik"].is_null() && r["gci_celik_status"] == "not computed (G6)", "{r}");
    assert!(r["nominal"].get("gci_celik").is_none() && r["nominal"]["fs"] == 3.0 && r["nominal"]["p_gci"] == 0.5, "{}", r["nominal"]);
    let e_a = (0.5 + 0.04 * 0.7f64.powf(0.3) - (0.5 + 0.04 * 0.5f64.powf(0.3))) / (0.5 + 0.04 * 0.5f64.powf(0.3));
    let expect = 3.0 * e_a / (1.4f64.sqrt() - 1.0);
    assert!((r["gci_fine"].as_f64().unwrap() - expect).abs() < 5e-3 * expect, "{} against {expect}", r["gci_fine"]);
    let rows = std::fs::read_to_string(&csv).unwrap();
    let head: Vec<&str> = rows.lines().next().unwrap().split(',').collect();
    let cn = rows.lines().find(|l| l.starts_with("cn,")).unwrap().split(',').collect::<Vec<_>>();
    let at = |c: &str| cn[head.iter().position(|h| *h == c).unwrap()];
    assert_eq!((at("gci_celik_pct"), at("gci_celik_pct_nominal"), at("gci_celik_status")), ("", "", "not computed (G6)"));
    assert!(!at("gci_fine_pct").is_empty() && !at("gci_fine_pct_nominal").is_empty());
    // an order of 0.05 is noise or not asymptotic: refused
    ORDER.set(0.05);
    let td2 = TempDir::new("gci_g6_noise");
    let dirs = family(&td2, |_, _| {});
    ORDER.set(2.0);
    let o = run_with(&dirs.iter().map(|d| d.as_path()).collect::<Vec<_>>(), &["--json", js.to_str().unwrap()]);
    assert_eq!(o.status.code(), Some(3), "{}", text(&o).0);
    let j: Value = serde_json::from_str(&std::fs::read_to_string(&js).unwrap()).unwrap();
    let r = find(&j, "cn", "alpha 4");
    assert_eq!(r["computed"], false);
    assert!(r["result"].as_str().unwrap().starts_with("not computed: G6 order"), "{r}");
    assert!(r["gci_fine"].is_null() && r["gci_celik"].is_null());
}

/// RFC 4180: records of comma-separated fields, a field in double quotes may hold commas, quotes (doubled) and newlines.
fn parse_csv(text: &str) -> Vec<Vec<String>> {
    let (mut rows, mut row, mut field) = (Vec::new(), Vec::new(), String::new());
    let (mut quoted, mut chars) = (false, text.chars().peekable());
    while let Some(c) = chars.next() {
        match (c, quoted) {
            ('"', true) if chars.peek() == Some(&'"') => {
                field.push('"');
                chars.next();
            }
            ('"', _) => quoted = !quoted,
            (',', false) => row.push(std::mem::take(&mut field)),
            ('\n', false) => {
                row.push(std::mem::take(&mut field));
                rows.push(std::mem::take(&mut row));
            }
            _ => field.push(c),
        }
    }
    assert!(!quoted, "an unterminated quoted field");
    if !field.is_empty() || !row.is_empty() {
        row.push(field);
        rows.push(row);
    }
    rows
}

/// Every record of the CSV has the header's number of fields, and the gate columns of every record are the verdicts of the JSON.
fn assert_csv_matches_json(csv: &Path, json: &Path) {
    let rows = parse_csv(&std::fs::read_to_string(csv).unwrap());
    let head = &rows[0];
    for (i, r) in rows.iter().enumerate() {
        assert_eq!(r.len(), head.len(), "record {i} ({}) has {} fields against {} in the header", r[0], r.len(), head.len());
    }
    let j: Value = serde_json::from_str(&std::fs::read_to_string(json).unwrap()).unwrap();
    let results = results(&j);
    assert_eq!(rows.len() - 1, results.len());
    for (r, res) in rows[1..].iter().zip(results) {
        let at = |c: &str| &r[head.iter().position(|h| h == c).unwrap_or_else(|| panic!("no column {c}"))];
        assert_eq!(at("quantity"), res["quantity"].as_str().unwrap());
        for g in res["gates"].as_array().unwrap() {
            let col = format!("{}_{}", g["gate"].as_str().unwrap().to_lowercase(), g["name"].as_str().unwrap());
            assert_eq!(at(&col), g["verdict"].as_str().unwrap(), "{} {}: column {col}", res["quantity"], res["case"]);
        }
        assert_eq!(at("computed"), &res["computed"].to_string());
        assert_eq!(at("result"), res["result"].as_str().unwrap());
        assert_eq!(at("gci_fine_pct").is_empty(), res["gci_fine_percent"].is_null());
    }
}

#[test]
fn the_csv_of_failed_missing_and_oscillating_families_is_aligned_with_its_header_and_the_json() {
    // a case that failed on the coarsest level: no values, a verdict per gate
    let td = TempDir::new("gci_csv_failed");
    let dirs = family(&td, |i, s| s.failed_a4 = i == 2);
    let (csv, js) = (td.join("g.csv"), td.join("g.json"));
    let paths: Vec<&Path> = dirs.iter().map(|d| d.as_path()).collect();
    let o = run_with(&paths, &["--out", csv.to_str().unwrap(), "--json", js.to_str().unwrap()]);
    assert_eq!(o.status.code(), Some(3), "{}", text(&o).0);
    assert_csv_matches_json(&csv, &js);
    let j: Value = serde_json::from_str(&std::fs::read_to_string(&js).unwrap()).unwrap();
    let cn = find(&j, "cn", "alpha 4");
    assert_eq!(cn["gates"][3]["verdict"], "fail");
    assert!(cn["gates"][3]["detail"].as_str().unwrap().contains("has no result"), "{cn}");
    // an oscillating family: the middle level goes up and comes back
    BUMP.set(0.5);
    let td2 = TempDir::new("gci_csv_oscillating");
    let dirs = family(&td2, |_, _| {});
    BUMP.set(0.0);
    let (csv2, js2) = (td2.join("g.csv"), td2.join("g.json"));
    let o = run_with(&dirs.iter().map(|d| d.as_path()).collect::<Vec<_>>(), &["--out", csv2.to_str().unwrap(), "--json", js2.to_str().unwrap()]);
    assert_eq!(o.status.code(), Some(3));
    assert_csv_matches_json(&csv2, &js2);
    let j: Value = serde_json::from_str(&std::fs::read_to_string(&js2).unwrap()).unwrap();
    let cn = find(&j, "cn", "alpha 4");
    assert_eq!(cn["gates"][4]["verdict"], "fail", "{cn}");
    assert!(cn["gates"][4]["detail"].as_str().unwrap().contains("oscillatory"), "{cn}");
    // a diverging sequence (the finer pair changes more than the coarser pair)
    ORDER.set(-0.5);
    let td3 = TempDir::new("gci_csv_diverging");
    let dirs = family(&td3, |_, _| {});
    ORDER.set(2.0);
    let (csv3, js3) = (td3.join("g.csv"), td3.join("g.json"));
    let o = run_with(&dirs.iter().map(|d| d.as_path()).collect::<Vec<_>>(), &["--out", csv3.to_str().unwrap(), "--json", js3.to_str().unwrap()]);
    assert_eq!(o.status.code(), Some(3));
    assert_csv_matches_json(&csv3, &js3);
}

#[test]
fn a_failed_case_in_the_table_of_the_runner_is_a_failed_case_for_the_gci() {
    use cfd::case::{CaseResult, CaseSpec};
    use cfd::config::AlphaMode;
    use cfd::convergence::{Classification, Status};
    use cfd::runner::{write_cases_csv, CaseOutcome};
    // The coarsest level of the family lost its case at alpha 4 (diverged). Its cfd_cases.csv is written by the writer of
    // the runner, with the failed row the product gives: no values, the classification of the history the case left.
    let td = TempDir::new("gci_runner_failed");
    let dirs = family(&td, |_, _| {});
    let level = &dirs[2];
    let done0: CaseResult = serde_json::from_str(&std::fs::read_to_string(level.join("cfd/m2.000_a00.00/done.json")).unwrap()).unwrap();
    let diverged = Classification { status: Status::Diverged, reason: "rms[Rho] is not finite at iteration 91".into(), rows_judged: 91, ..Default::default() };
    let outcomes = vec![
        CaseOutcome { spec: CaseSpec::new(2.0, 0.0), result: Some(done0), error: None, cached: false, warm: false, assessment: Classification::default() },
        CaseOutcome {
            spec: CaseSpec::new(2.0, 4.0),
            result: None,
            error: Some("[IY-F119] not converged".into()),
            cached: false,
            warm: true,
            assessment: diverged,
        },
    ];
    write_cases_csv(&level.join("cfd_cases.csv"), &outcomes, &[], AlphaMode::Single).unwrap();
    std::fs::remove_file(level.join("cfd/m2.000_a04.00/done.json")).unwrap();
    let (csv, js) = (td.join("g.csv"), td.join("g.json"));
    let paths: Vec<&Path> = dirs.iter().map(|d| d.as_path()).collect();
    let o = run_with(&paths, &["--out", csv.to_str().unwrap(), "--json", js.to_str().unwrap()]);
    let (out, err) = text(&o);
    assert_eq!(o.status.code(), Some(3), "stdout:\n{out}\nstderr:\n{err}");
    assert_csv_matches_json(&csv, &js);
    let j: Value = serde_json::from_str(&std::fs::read_to_string(&js).unwrap()).unwrap();
    // Every quantity of the failed case fails G4 with the status the case was classified in; the axial force at alpha 0, whose
    // case finished on every level, is not affected.
    for q in ["cn", "ca_cfd", "nose_moment"] {
        let r = find(&j, q, "alpha 4");
        assert_eq!(r["gates"][3]["verdict"], "fail", "{q}: {r}");
        let detail = r["gates"][3]["detail"].as_str().unwrap();
        assert!(detail.contains("has no result") && detail.contains("classified diverged"), "{q}: {detail}");
        assert_eq!(r["computed"], false);
    }
    let ca0 = find(&j, "ca_cfd", "alpha 0");
    assert_eq!(ca0["computed"], true, "{ca0}");
}

#[test]
fn the_reported_gci_in_the_units_of_the_quantity_and_the_flag_for_a_gci_above_the_value() {
    let td = TempDir::new("gci_abs");
    let dirs = family(&td, |_, _| {});
    let (csv, js) = (td.join("g.csv"), td.join("g.json"));
    let paths: Vec<&Path> = dirs.iter().map(|d| d.as_path()).collect();
    let o = run_with(&paths, &["--out", csv.to_str().unwrap(), "--json", js.to_str().unwrap()]);
    assert_eq!(o.status.code(), Some(0), "{}", text(&o).0);
    assert!(text(&o).0.contains("GCI_fine abs"));
    let j: Value = serde_json::from_str(&std::fs::read_to_string(&js).unwrap()).unwrap();
    let r = find(&j, "cn", "alpha 4");
    let (pct, abs) = (r["gci_fine_percent"].as_f64().unwrap(), r["gci_fine_abs"].as_f64().unwrap());
    assert!((abs - pct / 100.0 * 0.51).abs() < 1e-12, "{abs} against {pct} % of 0.51");
    let rows = parse_csv(&std::fs::read_to_string(&csv).unwrap());
    let col = rows[0].iter().position(|h| h == "gci_fine_abs").unwrap();
    assert!((rows.iter().find(|r| r[0] == "cn").unwrap()[col].parse::<f64>().unwrap() - abs).abs() < 1e-9 * abs);
    // a value that is small against its change between the levels: the uncertainty exceeds the value; the row stays computed
    BUMP.set(0.0);
    let td2 = TempDir::new("gci_unresolved");
    ORDER.set(2.0);
    let dirs = family(&td2, |_, _| {});
    // rewrite the finest value of cn to nearly 0 in the table of every level: 0.51 -> 0.52 -> 0.538 becomes 0.001 -> 0.4 -> 0.9
    for (d, v) in dirs.iter().zip(["1e-3", "4e-1", "9e-1"]) {
        let path = d.join("cfd_cases.csv");
        let text = std::fs::read_to_string(&path).unwrap();
        let lines: Vec<String> = text
            .lines()
            .map(|l| {
                let mut f: Vec<String> = l.split(',').map(str::to_string).collect();
                if f.get(1).is_some_and(|a| a == "4") && f.get(2).is_some_and(|st| st != "combined") && f[0] == "2" {
                    f[6] = v.to_string();
                }
                f.join(",")
            })
            .collect();
        std::fs::write(&path, lines.join("\n") + "\n").unwrap();
    }
    let js2 = td2.join("g.json");
    let o = run_with(&dirs.iter().map(|d| d.as_path()).collect::<Vec<_>>(), &["--json", js2.to_str().unwrap()]);
    let (out, _) = text(&o);
    let j: Value = serde_json::from_str(&std::fs::read_to_string(&js2).unwrap()).unwrap();
    let r = find(&j, "cn", "alpha 4");
    assert_eq!(r["computed"], true, "{r}");
    assert!(r["gci_fine"].as_f64().unwrap() > 1.0, "{r}");
    assert!(r["flags"].as_array().unwrap().iter().any(|f| f == "GCI above 100 % of f1: not resolved"), "{r}");
    assert!(r["warnings"].as_array().unwrap().iter().any(|w| w.as_str().unwrap().starts_with("[IY-F545] the reported GCI is ")), "{r}");
    assert!(out.contains("warning[IY-F545]") && out.contains("computed (GCI above 100 % of f1: not resolved"), "{out}");
}

#[test]
fn quiet_still_prints_the_conditional_estimate_statement() {
    let td = TempDir::new("gci_quiet");
    let dirs = family(&td, |_, _| {});
    let paths: Vec<&Path> = dirs.iter().map(|d| d.as_path()).collect();
    let o = Command::new(env!("CARGO_BIN_EXE_ignisyeet")).arg("-q").arg("cfd-gci").args(&paths).output().unwrap();
    let (out, _) = text(&o);
    assert_eq!(o.status.code(), Some(0));
    assert!(
        out.contains("The GCI is a conditional estimate of the discretisation error under the gates G1-G7 listed here, not a bound on the error."),
        "{out}"
    );
    assert!(!out.contains("Gates of the levels"), "{out}");
}

// ---------------------------------------------------------------------------------------------------------------------
// The least-squares estimate (Eça and Hoekstra 2014) with four or more levels

fn family_n(root: &Path, n: i32, tweak: impl Fn(i32, &mut Spec)) -> Vec<PathBuf> {
    (0..n)
        .map(|i| {
            let mut s = spec(i);
            tweak(i, &mut s);
            level_dir(root, &format!("level{}", i + 1), &s)
        })
        .collect()
}

/// The least-squares columns of the CSV are those of the JSON, filled on the rows of the finest triplet only.
fn assert_ls_csv_matches_json(csv: &Path, json: &Path) {
    let rows = parse_csv(&std::fs::read_to_string(csv).unwrap());
    let head = &rows[0];
    for (i, r) in rows.iter().enumerate() {
        assert_eq!(r.len(), head.len(), "record {i} ({}) has {} fields against {} in the header", r[0], r.len(), head.len());
    }
    assert_eq!(
        &head[head.len() - 9..],
        ["ls_u_pct", "ls_u_abs", "ls_p", "ls_fit", "ls_sigma", "ls_fs", "ls_phi0", "ls_result", "ls_flags"],
        "the columns come last"
    );
    let j: Value = serde_json::from_str(&std::fs::read_to_string(json).unwrap()).unwrap();
    for (r, res) in rows[1..].iter().zip(results(&j)) {
        let at = |c: &str| &r[head.iter().position(|h| h == c).unwrap()];
        let finest = res["triplet"] == "L1-L3";
        for c in ["ls_u_pct", "ls_u_abs", "ls_p", "ls_sigma", "ls_fs", "ls_phi0"] {
            match res[c].as_f64() {
                Some(v) => assert!((at(c).parse::<f64>().unwrap() - v).abs() <= 1e-9 * v.abs(), "{c}: {} against {v}", at(c)),
                None => assert!(at(c).is_empty(), "{c}: {}", at(c)),
            }
        }
        assert_eq!(at("ls_fit"), res["ls_fit"].as_str().unwrap_or(""));
        assert_eq!(at("ls_result"), res["ls_result"].as_str().unwrap_or(""));
        let flags: Vec<&str> = res["ls_flags"].as_array().map_or(Vec::new(), |a| a.iter().map(|f| f.as_str().unwrap()).collect());
        assert_eq!(at("ls_flags"), &flags.join("; "));
        assert_eq!(!at("ls_result").is_empty(), finest, "{} {}", res["quantity"], res["triplet"]);
    }
}

#[test]
fn four_levels_give_a_least_squares_uncertainty_beside_the_gci() {
    let td = TempDir::new("gci_ls_ok");
    let dirs = family_n(&td, 4, |_, _| {});
    let (csv, js) = (td.join("g.csv"), td.join("g.json"));
    let paths: Vec<&Path> = dirs.iter().map(|d| d.as_path()).collect();
    let o = run_with(&paths, &["--out", csv.to_str().unwrap(), "--json", js.to_str().unwrap()]);
    let (out, err) = text(&o);
    assert_eq!(o.status.code(), Some(0), "{out}\n{err}");
    assert!(out.contains("Least-squares uncertainty (Eça and Hoekstra 2014) of the finest level over all 4 levels"), "{out}");
    assert!(out.contains("5 of 5 quantities have a least-squares uncertainty; 5 of 5 have an uncertainty from either estimator."), "{out}");
    assert_csv_matches_json(&csv, &js);
    assert_ls_csv_matches_json(&csv, &js);
    let j: Value = serde_json::from_str(&std::fs::read_to_string(&js).unwrap()).unwrap();
    assert_eq!((j["summary"]["least_squares_computed"].as_u64(), j["summary"]["complete"].as_bool()), (Some(5), Some(true)));
    assert!(j["method"]["least_squares"]["reference"].as_str().unwrap().contains("10.1016/j.jcp.2014.01.006"));
    // cn = 0.5 + 0.04 h^2: an exact power law of order 2, so U = 1.25 |f1 - f0| (the cell counts are whole numbers: to 1e-3)
    let r = find(&j, "cn", "alpha 4");
    assert_eq!(r["triplet"], "L1-L3");
    assert_eq!(r["ls_result"], "computed", "{r}");
    let u = r["ls_u_abs"].as_f64().unwrap();
    assert!((u - 1.25 * 0.01).abs() < 1e-3 * 0.0125, "U {u}");
    assert!((r["ls_u_pct"].as_f64().unwrap() - 100.0 * u / 0.51).abs() < 1e-12);
    assert!((r["ls_p"].as_f64().unwrap() - 2.0).abs() < 1e-2 && r["ls_fs"] == 1.25 && (r["ls_phi0"].as_f64().unwrap() - 0.5).abs() < 1e-4, "{r}");
    // the cell counts are rounded: the fitted order is 2 to 1e-5 and may lie just above 2, where the fit of h^2 takes over
    assert!(["power_law", "second_order"].iter().any(|k| r["ls_fit"].as_str().unwrap().starts_with(k)), "{r}");
    assert_eq!(r["least_squares"]["gates"].as_array().unwrap().len(), 4);
    assert_eq!(r["least_squares"]["estimate"]["u_abs_by_level"].as_array().unwrap().len(), 4);
    // the precedence: the larger of the two
    let pref = &r["preferred_uncertainty"];
    let g = r["gci_fine_abs"].as_f64().unwrap();
    assert_eq!(pref["abs"].as_f64().unwrap(), g.max(u));
    assert_eq!(pref["source"], if u > g { "least_squares" } else { "gci" });
    // what a conversion to a standard uncertainty needs: the safety factor and whether the fit was poor
    assert_eq!((pref["fs"].as_f64(), pref["poor_fit"].as_bool()), (Some(1.25), Some(false)));
    assert!(pref["poor_fit_factor"].is_null() && (pref["percent"].as_f64().unwrap() - 100.0 * g.max(u) / 0.51).abs() < 1e-9);
    assert_eq!(j["summary"]["either_computed"], 5);
    // the coarser triplet carries no least-squares field
    let coarse = results(&j).into_iter().find(|x| x["quantity"] == "cn" && x["triplet"] == "L2-L4").unwrap();
    assert!(coarse["ls_u_abs"].is_null() && coarse["ls_result"].is_null() && coarse["least_squares"].is_null() && coarse["preferred_uncertainty"].is_null());
}

#[test]
fn a_family_the_triplets_refuse_is_complete_with_its_least_squares_uncertainty() {
    // the second level goes up and comes back: every triplet is oscillatory (G5), the fit over the four levels stands
    BUMP.set(0.5);
    let td = TempDir::new("gci_ls_oscillating");
    let dirs = family_n(&td, 4, |_, _| {});
    BUMP.set(0.0);
    let (csv, js) = (td.join("g.csv"), td.join("g.json"));
    let paths: Vec<&Path> = dirs.iter().map(|d| d.as_path()).collect();
    let o = run_with(&paths, &["--out", csv.to_str().unwrap(), "--json", js.to_str().unwrap()]);
    let (out, err) = text(&o);
    assert_eq!(o.status.code(), Some(0), "a quantity counts when either estimator is computed\n{out}\n{err}");
    assert!(out.contains("0 of 5 quantities computed.") && out.contains("5 of 5 quantities have a least-squares uncertainty"), "{out}");
    assert_csv_matches_json(&csv, &js);
    assert_ls_csv_matches_json(&csv, &js);
    let j: Value = serde_json::from_str(&std::fs::read_to_string(&js).unwrap()).unwrap();
    assert_eq!((j["summary"]["all_computed"].as_bool(), j["summary"]["complete"].as_bool()), (Some(false), Some(true)));
    let r = find(&j, "cn", "alpha 4");
    assert!(r["result"].as_str().unwrap().starts_with("not computed: G5"), "{r}");
    assert_eq!(r["ls_result"], "computed");
    assert_eq!(r["preferred_uncertainty"]["source"], "least_squares");
    assert_eq!(r["preferred_uncertainty"]["abs"], r["ls_u_abs"]);
    // the exact value is 0.5 (f1 = 0.51): the uncertainty contains it
    assert!(r["ls_u_abs"].as_f64().unwrap() >= 0.01, "{r}");
}

#[test]
fn a_case_that_is_not_converged_on_the_finest_level_leaves_neither_estimate() {
    let td = TempDir::new("gci_ls_stalled");
    let dirs = family_n(&td, 4, |i, s| {
        if i == 0 {
            s.convergence_a4 = "stalled";
        }
    });
    let (csv, js) = (td.join("g.csv"), td.join("g.json"));
    let paths: Vec<&Path> = dirs.iter().map(|d| d.as_path()).collect();
    let o = run_with(&paths, &["--out", csv.to_str().unwrap(), "--json", js.to_str().unwrap()]);
    let (out, err) = text(&o);
    assert_eq!(o.status.code(), Some(3), "{out}\n{err}");
    assert!(
        err.contains("INCOMPLETE RESULTS: [IY-O048] cfd-gci: 4 of 5 quantities have neither a GCI nor a least-squares uncertainty (1 GCI computed, 1 least-squares computed)"),
        "{err}"
    );
    assert!(out.contains("not computed: G4 iterative (not_converged)") && out.contains("Least-squares estimate not computed"), "{out}");
    assert_csv_matches_json(&csv, &js);
    assert_ls_csv_matches_json(&csv, &js);
    let j: Value = serde_json::from_str(&std::fs::read_to_string(&js).unwrap()).unwrap();
    let r = find(&j, "cn", "alpha 4");
    assert!(r["ls_result"].as_str().unwrap().starts_with("not computed: G4 iterative: every case used has to be converged: level 1 is stalled"), "{r}");
    assert!(r["ls_u_abs"].is_null() && r["preferred_uncertainty"].is_null());
    // the estimate is still there for inspection
    assert!(r["least_squares"]["estimate"]["selected"]["fit"].is_string() && r["least_squares"]["estimate"]["u_abs_by_level"].is_null());
    // the axial force at alpha 0 does not depend on the stalled case: both estimators
    assert_eq!(find(&j, "ca_cfd", "alpha 0")["ls_result"], "computed");
}

#[test]
fn three_levels_say_that_the_least_squares_estimate_needs_four() {
    let td = TempDir::new("gci_ls_three");
    let dirs = family(&td, |_, _| {});
    let (csv, js) = (td.join("g.csv"), td.join("g.json"));
    let paths: Vec<&Path> = dirs.iter().map(|d| d.as_path()).collect();
    let o = run_with(&paths, &["--out", csv.to_str().unwrap(), "--json", js.to_str().unwrap()]);
    let (out, _) = text(&o);
    assert_eq!(o.status.code(), Some(0));
    assert!(out.contains("Least-squares uncertainty (Eça and Hoekstra 2014): needs at least 4 levels, 3 given"), "{out}");
    assert_ls_csv_matches_json(&csv, &js);
    let j: Value = serde_json::from_str(&std::fs::read_to_string(&js).unwrap()).unwrap();
    let r = find(&j, "cn", "alpha 4");
    assert!(r["ls_result"].as_str().unwrap().starts_with("not computed: G1 levels: the least-squares estimate needs at least 4 levels, got 3"), "{r}");
    assert_eq!(r["preferred_uncertainty"]["source"], "gci");
}

#[test]
fn a_poor_least_squares_fit_and_an_uncertainty_above_the_value_are_flagged() {
    // the second level jumps by four times the coefficient: the fit is poor (sigma >= Delta) and U exceeds the value of cn
    BUMP.set(4.0);
    let td = TempDir::new("gci_ls_poor");
    let dirs = family_n(&td, 4, |_, _| {});
    BUMP.set(0.0);
    let (csv, js) = (td.join("g.csv"), td.join("g.json"));
    let paths: Vec<&Path> = dirs.iter().map(|d| d.as_path()).collect();
    let o = run_with(&paths, &["--out", csv.to_str().unwrap(), "--json", js.to_str().unwrap()]);
    let (out, err) = text(&o);
    assert_eq!(o.status.code(), Some(0), "flags do not change the exit status\n{out}\n{err}");
    assert!(out.contains("warning[IY-F545]: the least-squares uncertainty is "), "{out}");
    assert!(out.contains("warning[IY-F546]: the least-squares fit is poor (sigma = "), "{out}");
    assert!(out.contains("computed (U above 100 % of f1: not resolved, poor fit: sigma >= Delta)"), "{out}");
    assert_csv_matches_json(&csv, &js);
    assert_ls_csv_matches_json(&csv, &js);
    let j: Value = serde_json::from_str(&std::fs::read_to_string(&js).unwrap()).unwrap();
    let r = find(&j, "cn", "alpha 4");
    assert_eq!(r["ls_result"], "computed", "{r}");
    assert_eq!(r["ls_flags"], json!(["U above 100 % of f1: not resolved", "poor fit: sigma >= Delta"]));
    assert!(r["ls_u_pct"].as_f64().unwrap() > 100.0 && r["ls_fs"] == 3.0, "{r}");
    let warnings = r["least_squares"]["warnings"].as_array().unwrap();
    assert!(warnings[0].as_str().unwrap().starts_with("[IY-F545]") && warnings[1].as_str().unwrap().starts_with("[IY-F546]"), "{r}");
    let pref = &r["preferred_uncertainty"];
    assert_eq!((pref["source"].as_str(), pref["fs"].as_f64(), pref["poor_fit"].as_bool()), (Some("least_squares"), Some(3.0), Some(true)));
    assert_eq!(pref["poor_fit_factor"], r["least_squares"]["estimate"]["poor_fit_factor"]);
    assert!(pref["poor_fit_factor"].as_f64().unwrap() >= 3.0);
}
