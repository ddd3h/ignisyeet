// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
#[path = "../../../testutil/tmp.rs"]
mod test_tmp;
use aero::{AeroModel, AeroOptions, AeroTable};
use std::process::Command;
use test_tmp::TempDir;
fn command() -> Command {
    Command::new(env!("CARGO_BIN_EXE_ignisyeet"))
}
#[test]
fn usage_and_input_errors() {
    assert_eq!(command().arg("calibrate").status().unwrap().code(), Some(2));
    let dir = TempDir::new("calibrate_errors");
    let out = command().args(["calibrate", "missing.csv", "--scope", "test", "--out"]).arg(&*dir).output().unwrap();
    assert_eq!(out.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&out.stderr).contains("IY-O063"));
    let out = command().args(["calibrate", "missing.csv", "--scope", " ", "--out"]).arg(&*dir).output().unwrap();
    assert_eq!(out.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&out.stderr).contains("IY-O069"));
}
#[test]
fn sample_table_fit_lookup_and_flight() {
    let dir = TempDir::new("calibrate_sample");
    let geometry = geom::extract(&geom::sample::SampleRocket::default().mesh(), &geom::ExtractOptions::default()).unwrap();
    let model = AeroModel::new(geometry, AeroOptions::default());
    let table = AeroTable::build(&model, String::new(), aero::Extrapolation::Linear);
    let table_path = dir.join("aero_table.csv");
    table.save(&table_path).unwrap();
    let mut reference = "mach,quantity,value\n".to_string();
    for m in [0.0, 0.5, 1.0, 1.5, 2.0, 3.0] {
        let c = table.probe(m, 0.0);
        reference.push_str(&format!("{m},cna,{}\n{m},ca0,{}\n", c.cna * 1.1, c.ca_off * 1.1));
    }
    let path = dir.join("reference.csv");
    std::fs::write(&path, reference).unwrap();
    let output = dir.join("fit");
    let status =
        command().arg("calibrate").arg(&path).args(["--scope", "sample rocket", "--table"]).arg(&table_path).arg("--out").arg(&output).status().unwrap();
    assert!(status.success());
    let calibration = aero::calibration::Calibration::load(&output.join("aero_calibration.csv")).unwrap();
    assert!((calibration.factors_at(0.5).cn - 1.1).abs() < 1e-12);
    let mut calibrated = table.clone();
    calibrated.set_calibration(calibration).unwrap();
    assert!((calibrated.probe(0.5, 0.0).cna - table.probe(0.5, 0.0).cna * 1.1).abs() < 1e-12);
    // Use the shipped sample configuration for both flights, changing only the overlay.
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../..").canonicalize().unwrap();
    let stl = dir.join("rocket.stl");
    assert!(command().arg("sample-stl").arg(&stl).status().unwrap().success());
    let text = std::fs::read_to_string(root.join("examples/sample.toml"))
        .unwrap()
        .replace("sample_rocket.stl", stl.to_str().unwrap())
        .replace("sample_motor.eng", root.join("examples/sample_motor.eng").to_str().unwrap());
    let config = dir.join("sample.toml");
    std::fs::write(&config, text).unwrap();
    let flight = |name: &str, cal: bool| {
        let out = dir.join(name);
        let mut cmd = command();
        cmd.arg("sim").arg(&config).args(["--set", "aero.method=table", "--set"]).arg(format!("aero.table={}", table_path.display())).arg("--out").arg(&out);
        if cal {
            cmd.arg("--set").arg(format!("aero.calibration={}", output.join("aero_calibration.csv").display()));
        }
        let result = cmd.output().unwrap();
        assert!([Some(0), Some(3)].contains(&result.status.code()), "{}", String::from_utf8_lossy(&result.stderr));
        let summary: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(out.join("summary.json")).unwrap()).unwrap();
        summary["apogee"].as_f64().unwrap()
    };
    assert!(flight("calibrated", true) < flight("raw", false));
}

#[test]
fn rejects_non_finite_weights_and_fit_results() {
    let dir = TempDir::new("calibrate_nonfinite");
    // The third row is finite but its factor is far outside the range the calibration table accepts: the table check refuses it.
    for (value, raw, sigma, code) in [("1", "1", "1e-300", "IY-O068"), ("1e300", "1e-300", "1", "IY-O068"), ("1e200", "1", "", "IY-A071")] {
        let path = dir.join("reference.csv");
        std::fs::write(
            &path,
            format!("mach,quantity,value,model,sigma_rel\n0,cna,{value},{raw},{sigma}\n1,cna,{value},{raw},{sigma}\n2,cna,{value},{raw},{sigma}\n"),
        )
        .unwrap();
        let output = dir.join("fit");
        let out = command().arg("calibrate").arg(path).args(["--scope", "test", "--out"]).arg(&output).output().unwrap();
        assert_eq!(out.status.code(), Some(1));
        assert!(String::from_utf8_lossy(&out.stderr).contains(code), "{}", String::from_utf8_lossy(&out.stderr));
        assert!(!output.exists());
    }
}
#[test]
fn overlay_uses_shared_range_and_reports_dropped_machs() {
    let dir = TempDir::new("calibrate_intersection");
    for (start, success) in [(1, true), (3, false)] {
        let path = dir.join("reference.csv");
        let mut text = "mach,quantity,value,model\n".to_owned();
        for m in 0..4 {
            text.push_str(&format!("{m},cna,11,10\n"));
        }
        for m in start..start + 3 {
            text.push_str(&format!("{m},ca0,0.33,0.3\n"));
        }
        std::fs::write(&path, text).unwrap();
        let output = dir.join(format!("fit{start}"));
        let out = command().arg("calibrate").arg(path).args(["--scope", "test", "--out"]).arg(&output).output().unwrap();
        if success {
            assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
            let json: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(output.join("aero_calibration.json")).unwrap()).unwrap();
            assert_eq!(json["overlay_machs"], serde_json::json!([1.0, 2.0, 3.0]));
            assert_eq!(json["dropped_machs"], serde_json::json!([0.0]));
            assert_eq!(json["families"][0]["mach_min"], 0.0);
            assert_eq!(json["families"][1]["mach_min"], 1.0);
            let csv = std::fs::read_to_string(output.join("aero_calibration.csv")).unwrap();
            let machs: Vec<f64> = csv.lines().filter(|l| !l.starts_with('#')).skip(1).map(|l| l.split(',').next().unwrap().parse().unwrap()).collect();
            assert_eq!(machs, vec![1.0, 2.0, 3.0]);
            assert!(String::from_utf8_lossy(&out.stdout).contains("Mach values dropped from overlay: [0.0]"));
        } else {
            assert_eq!(out.status.code(), Some(1));
            assert!(String::from_utf8_lossy(&out.stderr).contains("intersection"));
            assert!(!output.exists());
        }
    }
}
