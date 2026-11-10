// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! The RANS defaults against the case files of a stored run.
//!
//! `tests/data/rans_basic_finner/` holds the input of a RANS run of the Basic Finner with the limiter and the formulation written out
//! (`limiter = "venkatakrishnan"`, `nondimensional = true`, `alpha_mode = "mirror"`) and some of the SU2 files that run wrote:
//! a cold-start case, a startup stage, the warm-started cases of an alpha chain and the lowest and the highest Mach number.
//! A configuration that leaves the two keys out must write those files byte for byte (the paths aside: the mesh file is the one
//! the file names), and so must the one that writes them out. The settings of the earlier defaults, written out, give the same
//! files with the Van Albada edge limiter and the SI units.

use crate::config::Config;
use crate::{aero_options, geometry};
use cfd::case::CaseSpec;
use cfd::su2cfg::{su2_config_case, CaseFiles, Stage};
use std::path::{Path, PathBuf};

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/rans_basic_finner")
}

/// The input of the stored run with `extra` lines in `[aero.cfd]` and the settings the run was started with on the command line
/// (`--set aero.cfd.model="rans"`; the machs, angles and resources do not enter the SU2 files). `eng` is the only line that
/// differs from the stored input: the motor file is found in `examples/` here.
fn config(extra: &str) -> Config {
    let text = std::fs::read_to_string(data().join("bf_rans.toml")).unwrap();
    let text = text.replace("eng = \"sample_motor.eng\"", "eng = \"../sample_motor.eng\"").replace("model = \"euler\"", "model = \"rans\"");
    let text = text.replace("[aero.cfd]\n", &format!("[aero.cfd]\n{extra}\n"));
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/basic_finner");
    Config::from_value(toml::from_str(&text).unwrap(), Some(&dir)).unwrap()
}

/// The SU2 text the configuration writes for the case of the stored file `name` (`<case>.case.cfg` or `<case>.case_startup.cfg`),
/// with the stage, the restart file and the mesh path that file names.
fn written(cfg: &Config, name: &str, stored: &str) -> String {
    let (case, kind) = name.strip_suffix(".cfg").and_then(|n| n.rsplit_once('.')).unwrap();
    let (mach, alpha) = case.trim_start_matches('m').split_once("_a").unwrap();
    let spec = CaseSpec::new(mach.parse().unwrap(), alpha.parse().unwrap());
    let key = |k: &str| stored.lines().find_map(|l| l.strip_prefix(&format!("{k}= "))).map(str::to_string);
    let files = CaseFiles {
        mesh: key("MESH_FILENAME").unwrap(),
        restart_from: key("SOLUTION_FILENAME"),
        stage: if kind == "case_startup" { Stage::Startup } else { Stage::Final },
        conservative: false,
        reduced_turb_cfl: false,
    };
    let g = geometry(cfg).unwrap();
    let atm = aero_options(cfg).unwrap().atmosphere.at(cfg.launch.altitude);
    su2_config_case(&cfg.cfd_options(), &spec, &cfd::ref_dims(&g), &atm, &files)
}

fn stored_files() -> Vec<(String, String)> {
    let mut v: Vec<(String, String)> = std::fs::read_dir(data())
        .unwrap()
        .filter_map(|e| {
            let name = e.unwrap().file_name().to_string_lossy().to_string();
            name.ends_with(".cfg").then(|| (name.clone(), std::fs::read_to_string(data().join(&name)).unwrap()))
        })
        .collect();
    v.sort();
    v
}

const SI_LINE: &str = "REF_DIMENSIONALIZATION= DIMENSIONAL";
const ND_LINE: &str = "REF_DIMENSIONALIZATION= FREESTREAM_PRESS_EQ_ONE";
const EDGE_LINE: &str = "SLOPE_LIMITER_FLOW= VAN_ALBADA_EDGE";
const VENKAT_LINES: &str = "SLOPE_LIMITER_FLOW= VENKATAKRISHNAN\nVENKAT_LIMITER_COEFF= 0.05";

#[test]
fn the_rans_defaults_write_the_case_files_of_the_stored_run_byte_for_byte() {
    let files = stored_files();
    assert!(files.len() >= 9, "{} stored files", files.len());
    let default = config("");
    let spelled = config("limiter = \"venkatakrishnan\"\nnondimensional = true");
    assert_eq!(default.cfd_options().effective_limiter(), Some(cfd::Limiter::Venkatakrishnan));
    assert!(default.cfd_options().is_nondimensional() && spelled.cfd_options().is_nondimensional());
    let (mut startups, mut warm, mut cold, mut second_order) = (0, 0, 0, 0);
    for (name, stored) in &files {
        assert!(stored.contains(ND_LINE) && !stored.contains(SI_LINE), "{name}");
        assert_eq!(written(&default, name, stored), *stored, "default keys: {name}");
        assert_eq!(written(&spelled, name, stored), *stored, "written-out keys: {name}");
        startups += usize::from(name.ends_with(".case_startup.cfg"));
        warm += usize::from(stored.contains("SOLUTION_FILENAME= ../"));
        cold += usize::from(stored.contains("SOLUTION_FILENAME= restart_startup.dat"));
        second_order += usize::from(stored.contains("SLOPE_LIMITER_FLOW= VENKATAKRISHNAN") && stored.contains("VENKAT_LIMITER_COEFF= 0.05"));
    }
    // Every kind of file is among them.
    assert!(startups >= 2 && warm >= 3 && cold >= 3 && second_order == warm + cold);
}

#[test]
fn the_settings_of_the_earlier_defaults_written_out_write_the_earlier_files() {
    let old = config("limiter = \"van_albada_edge\"\nnondimensional = false");
    assert_eq!(old.cfd_options().effective_limiter(), Some(cfd::Limiter::VanAlbadaEdge));
    assert!(!old.cfd_options().is_nondimensional());
    for (name, stored) in stored_files() {
        let want = stored.replace(ND_LINE, SI_LINE).replace(VENKAT_LINES, EDGE_LINE);
        assert_ne!(want, stored, "{name}");
        assert_eq!(written(&old, &name, &stored), want, "{name}");
    }
    // The keys are independent: each alone moves its own lines.
    let edge = config("limiter = \"van_albada_edge\"");
    let si = config("nondimensional = false");
    for (name, stored) in stored_files() {
        assert_eq!(written(&edge, &name, &stored), stored.replace(VENKAT_LINES, EDGE_LINE), "{name}");
        assert_eq!(written(&si, &name, &stored), stored.replace(ND_LINE, SI_LINE), "{name}");
    }
}

#[test]
fn a_jst_configuration_with_the_keys_left_out_is_valid_and_in_si_units() {
    let jst = config("scheme = \"jst\"");
    assert!(!jst.cfd_options().is_nondimensional() && jst.cfd_options().effective_limiter().is_none());
    let (name, stored) = stored_files().into_iter().find(|(n, _)| n == "m3.147_a00.00.case.cfg").unwrap();
    let text = written(&jst, &name, &stored);
    assert!(text.contains(SI_LINE) && text.contains("CONV_NUM_METHOD_FLOW= JST") && !text.contains("LIMITER"), "{text}");
}
