// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! `ignisyeet cfd-gci DIR DIR DIR [DIR...]`: the grid convergence index of the quantities of finished CFD runs that differ only
//! in `aero.cfd.size_factor`, computed only where its applicability conditions hold ([`cfd::gci`]).
//!
//! Each DIR is the output directory of `ignisyeet aero`. This module reads what the run left there, builds the
//! [`cfd::gci::LevelInfo`] and the [`cfd::gci::QuantityInput`]s for [`cfd::gci::assess_study`] and writes the table, the CSV and
//! the JSON.
//!
//! Read from a level directory `DIR`:
//!
//! * `cfd_cases.csv` (by column name): the cases with `cn_raw`, `ca_cfd`, `nose_moment_raw`, `xcp_raw_m`, the status, the RANS
//!   verdict and the `convergence` classification (a case is converged for G4 only when its status and its classification
//!   are, as for the nodes of the table). Rows with `status = combined` are not cases.
//! * `cfd_report.json`: `family_hash` (the configuration hash without `size_factor`), `mesh_stats` (`size_factor`, `cells`,
//!   `size_bands`), `axial_breakdown` (wall and base part of the axial force of RANS cases), `diagnostics` (`cna_pitch`,
//!   `xcp_pitch` per Mach number of a general table), and the descriptors of the table.
//! * `aero_table.json`: the reference dimensions.
//! * the work directory `DIR/<workdir>` (the subdirectory with `mesh/params.json` or case directories; `cfd` by default):
//!   `mesh/mesh_stats.json`, `mesh/params.json` (far field), and per case `done.json` (iterative uncertainty) and `case.cfg`
//!   (solver settings).
//!
//! The quantities of a case are `cn`, `ca_cfd` (the axial coefficient the table takes from CFD), `nose_moment` (the moment
//! about the nose tip, `CN xcp`) and `xcp`; `cn`, `nose_moment` and `xcp` only for `alpha != 0`, because at zero incidence
//! they are zero by symmetry and what the solver returns is an offset. RANS cases whose report has the per-marker axial
//! coefficients add `ca_wall`, `ca_base` and `ca_total` (wall plus base, the monitored total). Per Mach number: `cna` and
//! `xcp_alpha0`, the slope and the centre of pressure of the pitch plane at zero incidence, where the report holds them.
//!
//! The iterative uncertainty is that of the convergence classification of the case (`done.json`, [`cfd::convergence`]) in
//! relative terms (uncertainty over mean of the series `CFz`, `CFx`, `xcp`) times the value, so no unit conversion enters:
//! `cn` from `CFz`, `ca_cfd` and `ca_total` from `CFx`, `xcp` from `xcp`, `nose_moment` from both. The wall and the base part of
//! a RANS case (`ca_wall`, `ca_base`, and `ca_cfd` of a case that takes the wall part only) are not judged by the
//! classification; their uncertainty comes from the force histories of the markers in the `history.csv` of the case
//! (`CFx(wall)`, `CFx(base)`, written with `AERO_COEFF_SURF`), by the same estimator over the same rows, window and horizon
//! ([`cfd::convergence::column_evidence`]). It is not known for a run without `done.json` or without that history; G4 is then
//! `not_tested`. For `cna` and `xcp_alpha0` the largest relative uncertainty of the cases they derive from is used.
//!
//! With four or more levels the least-squares uncertainty of Eça and Hoekstra (2014) ([`cfd::gci::least_squares`]) is reported
//! beside the triplets: a block after the table, the columns `ls_u_pct` ... `ls_result` at the end of the CSV (on the row of the
//! finest triplet of each quantity) and the same fields in the JSON, with `preferred_uncertainty`, the larger of the two where
//! both are computed. The exit status is 3 only when a quantity has neither.

use anyhow::{bail, Context, Result};
use cfd::case::{CaseResult, CaseSpec};
use cfd::convergence::{Classification, CoefficientEvidence};
use cfd::gci::{
    assess_study, Assessment, CaseState, Gate, GateResult, GciCriteria, Iterative, LevelBand, LevelInfo, MachMesh, ProblemFingerprint, QuantityInput,
    QuantityKey, Row, Sample, CONDITIONAL_STATEMENT,
};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

const CASES_CSV: &str = "cfd_cases.csv";
const REPORT_JSON: &str = "cfd_report.json";

/// What the column of the GCI of Celik et al. says where the observed order is outside the range in which it is computed.
const NOT_COMPUTED_G6: &str = "not computed (G6)";

/// The columns of the estimate of one refinement ratio in the CSV (`<name>_nominal`, `<name>_measured`).
const BASIS_COLUMNS: [&str; 11] = ["r21", "r32", "p", "f_ext", "e_a_pct", "e_ext_pct", "gci_celik_pct", "gci_celik_coarse_pct", "fs", "p_gci", "gci_fine_pct"];

/// Order of the quantities in the output.
const QUANTITY_ORDER: [&str; 9] = ["cn", "ca_cfd", "ca_total", "ca_wall", "ca_base", "nose_moment", "xcp", "cna", "xcp_alpha0"];

/// Runs the command. Returns the message of exit status 3 when a quantity could not be computed.
pub fn run(dirs: &[PathBuf], csv: Option<&Path>, json: Option<&Path>) -> Result<Option<String>> {
    let mut seen: Vec<PathBuf> = Vec::new();
    for d in dirs {
        let canon = d.canonicalize().unwrap_or_else(|_| d.clone());
        if seen.contains(&canon) {
            bail!("[IY-O046] cfd-gci: the directory {} is given twice; every level needs its own output directory", d.display());
        }
        seen.push(canon);
    }
    let levels: Vec<Level> = dirs.iter().map(|d| read_level(d)).collect::<Result<_>>()?;
    let (infos, quantities) = build_inputs(&levels);
    let a = assess_study(infos, quantities, &GciCriteria::default());
    let (ok, all) = a.counts();
    let quiet = crate::ui::ui().mode == crate::ui::Mode::Quiet;
    if quiet {
        // the one line that must not be lost
        println!("{CONDITIONAL_STATEMENT}");
    } else {
        print!("{}", table_text(&a));
        print!("{}", ls_table_text(&a));
    }
    super::print_warnings(&warning_lines(&a));
    if let Some(p) = csv {
        crate::outfile::write(p, csv_text(&a)?)?;
        crate::ui::ui().record(p);
    }
    if let Some(p) = json {
        crate::outfile::write(p, serde_json::to_string_pretty(&json_value(&a))?)?;
        crate::ui::ui().record(p);
    }
    // a quantity counts when either estimator is computed: the GCI of the finest triplet or, with 4 or more levels, the
    // least-squares estimate
    let ls_applies = a.levels.len() >= a.criteria.least_squares.levels_needed();
    Ok((!a.complete()).then(|| {
        if a.levels_gate.passed() && ls_applies {
            let (either, n) = a.counts_either();
            format!(
                "[IY-O048] cfd-gci: {} of {n} quantities have neither a GCI nor a least-squares uncertainty ({ok} GCI computed, {} least-squares computed); the gate that failed is in the result columns, the numbers are in the CSV and JSON",
                n - either,
                a.counts_least_squares()
            )
        } else if a.levels_gate.passed() {
            format!("[IY-O048] cfd-gci: the GCI of {} of {all} quantities was not computed ({ok} computed); the gate that failed is in the result column, the numbers are in the CSV and JSON", all - ok)
        } else {
            format!("[IY-O048] cfd-gci: no GCI was computed: {}", a.levels_gate.detail)
        }
    }))
}

// ---------------------------------------------------------------------------------------------------------------------
// Reading a level

/// One case of `cfd_cases.csv`.
struct CaseRow {
    spec: CaseSpec,
    status: String,
    convergence: String,
    /// `rans_verdict` (empty for Euler and in a table without the column).
    rans_verdict: String,
    cn: Option<f64>,
    ca_cfd: Option<f64>,
    nose_moment: Option<f64>,
    xcp: Option<f64>,
}

impl CaseRow {
    fn dir_name(&self) -> String {
        self.spec.dir_name()
    }
}

/// One level: its identity for the gates and what its cases hold.
struct Level {
    info: LevelInfo,
    rows: Vec<CaseRow>,
    workdir: Option<PathBuf>,
    report: Value,
}

fn num(s: &str) -> Option<f64> {
    s.trim().parse::<f64>().ok().filter(|v| v.is_finite())
}

fn read_json(path: &Path) -> Result<Value> {
    let text = std::fs::read_to_string(path)
        .with_context(|| format!("[IY-O044] cfd-gci: cannot read {}: is it the output directory of a finished `ignisyeet aero` CFD run?", path.display()))?;
    serde_json::from_str(&text).with_context(|| format!("[IY-O047] cfd-gci: {} is not valid JSON", path.display()))
}

/// The cases of `cfd_cases.csv` (without the `combined` rows of the mirror mode).
fn read_cases(path: &Path) -> Result<Vec<CaseRow>> {
    let text = std::fs::read_to_string(path)
        .with_context(|| format!("[IY-O044] cfd-gci: cannot read {}: is it the output directory of a finished `ignisyeet aero` CFD run?", path.display()))?;
    let mut lines = text.lines().filter(|l| !l.trim().is_empty());
    let head: Vec<&str> = lines.next().with_context(|| format!("[IY-O047] cfd-gci: {} is empty", path.display()))?.split(',').collect();
    let col = |n: &str| head.iter().position(|h| *h == n);
    for need in ["mach", "alpha_deg", "status", "cn_raw", "ca_cfd", "nose_moment_raw", "xcp_raw_m"] {
        if col(need).is_none() {
            bail!("[IY-O047] cfd-gci: {} has no column `{need}`", path.display());
        }
    }
    let (mach, alpha, status) = (col("mach").unwrap(), col("alpha_deg").unwrap(), col("status").unwrap());
    let (beta, roll, conv, verdict) = (col("beta_deg"), col("roll_hat"), col("convergence"), col("rans_verdict"));
    let (cn, ca, mom, xcp) = (col("cn_raw").unwrap(), col("ca_cfd").unwrap(), col("nose_moment_raw").unwrap(), col("xcp_raw_m").unwrap());
    let mut out = Vec::new();
    for (i, l) in lines.enumerate() {
        let f: Vec<&str> = l.split(',').collect();
        if f.len() != head.len() {
            bail!("[IY-O047] cfd-gci: {} line {} has {} fields, the header {}", path.display(), i + 2, f.len(), head.len());
        }
        if f[status] == "combined" {
            continue;
        }
        let get = |c: Option<usize>| c.and_then(|c| num(f[c])).unwrap_or(0.0);
        let spec = CaseSpec {
            mach: num(f[mach]).with_context(|| format!("[IY-O047] cfd-gci: {} line {}: bad mach", path.display(), i + 2))?,
            alpha_deg: num(f[alpha]).with_context(|| format!("[IY-O047] cfd-gci: {} line {}: bad alpha_deg", path.display(), i + 2))?,
            beta_deg: get(beta),
            roll_hat: get(roll),
        };
        out.push(CaseRow {
            spec,
            status: f[status].to_string(),
            convergence: conv.map(|c| f[c].to_string()).unwrap_or_default(),
            rans_verdict: verdict.map(|c| f[c].to_string()).unwrap_or_default(),
            cn: num(f[cn]),
            ca_cfd: num(f[ca]),
            nose_moment: num(f[mom]),
            xcp: num(f[xcp]),
        });
    }
    Ok(out)
}

/// The work directory of a run: `cfd` if it exists, otherwise the one subdirectory that holds `mesh/params.json` or case
/// directories.
fn find_workdir(dir: &Path) -> Option<PathBuf> {
    let looks_like = |d: &Path| {
        std::fs::read_dir(d).is_ok_and(|rd| {
            rd.flatten().any(|e| {
                let (p, name) = (e.path(), e.file_name().to_string_lossy().into_owned());
                p.is_dir() && (p.join("done.json").exists() || p.join("case.cfg").exists() || (name.starts_with("mesh") && p.join("params.json").exists()))
            })
        })
    };
    let default = dir.join("cfd");
    if default.is_dir() && looks_like(&default) {
        return Some(default);
    }
    let mut subs: Vec<PathBuf> = std::fs::read_dir(dir).ok()?.flatten().map(|e| e.path()).filter(|p| p.is_dir()).collect();
    subs.sort();
    subs.into_iter().find(|p| looks_like(p))
}

fn digest(text: &str) -> String {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    for b in text.bytes() {
        h ^= b as u64;
        h = h.wrapping_mul(0x100_0000_01b3);
    }
    format!("{h:016x}")
}

/// The SU2 configuration of a case without the lines that follow the warm-start chain (restart), the mesh file and the CFL
/// limits of a retry (`CFL_NUMBER`, the configured CFL, stays).
fn solver_digest(cfg_text: &str) -> String {
    let keep: Vec<&str> = cfg_text
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('%'))
        .filter(|l| {
            !["RESTART_SOL", "SOLUTION_FILENAME", "MESH_FILENAME", "CFL_ADAPT_PARAM", "CFL_REDUCTION_TURB"]
                .iter()
                .any(|k| l.starts_with(&format!("{k}=")) || l.starts_with(&format!("{k} =")))
        })
        .collect();
    digest(&keep.join("\n"))
}

fn json_f64(v: &Value, key: &str) -> Option<f64> {
    v.get(key).and_then(Value::as_f64)
}

/// Far-field descriptor of a mesh from its `params.json`.
fn far_field_text(p: &Value) -> Option<String> {
    let r = json_f64(p, "farfield_radius")?;
    Some(format!(
        "radius {:.9e} m, centre x {:.9e} m, body length {:.9e} m, domain {}, kind {}, symmetry {}",
        r,
        json_f64(p, "center_x").unwrap_or(f64::NAN),
        json_f64(p, "length").unwrap_or(f64::NAN),
        p.get("domain").and_then(Value::as_str).unwrap_or("?"),
        p.get("kind").and_then(Value::as_str).unwrap_or("?"),
        p.get("symmetry").map_or("?".to_string(), |s| s.to_string())
    ))
}

/// Descriptors of the table that must agree between the levels (from the report and the sidecar).
fn descriptor_text(report: &Value, sidecar: Option<&Value>) -> Option<String> {
    let mut parts: Vec<String> = Vec::new();
    for k in ["alpha_mode", "table_kind", "shape_symmetry", "domain", "betas_deg", "base_treatment", "fin_cant_ref_deg"] {
        if let Some(v) = report.get(k).filter(|v| !v.is_null()) {
            parts.push(format!("{k}={v}"));
        }
    }
    if let Some(s) = sidecar {
        for k in ["ref_area", "ref_diameter", "length", "moment_ref", "fin_count", "fin_roll_deg", "kind"] {
            if let Some(v) = s.get(k).filter(|v| !v.is_null()) {
                parts.push(format!("table.{k}={v}"));
            }
        }
    }
    (!parts.is_empty()).then(|| parts.join(" "))
}

fn bands_of(stats: &Value) -> Vec<LevelBand> {
    let Some(arr) = stats.get("size_bands").and_then(Value::as_array) else { return Vec::new() };
    arr.iter()
        .filter_map(|b| {
            Some(LevelBand {
                name: b.get("name")?.as_str()?.to_string(),
                from_m: json_f64(b, "from_m")?,
                to_m: json_f64(b, "to_m"),
                cells: b.get("cells").and_then(Value::as_u64).unwrap_or(0) as usize,
                median_m: json_f64(b, "median_m"),
            })
        })
        .collect()
}

fn mach_key(m: f64) -> i64 {
    (m * 1e6).round() as i64
}

/// The Mach number of a mesh directory `mesh-M<mach>` (`cfd::mesh::mesh_slot`: the Mach number in its shortest decimal form).
fn mach_of_mesh_dir(name: &str) -> Option<f64> {
    name.strip_prefix("mesh-M")?.parse::<f64>().ok().filter(|m| m.is_finite())
}

fn read_level(dir: &Path) -> Result<Level> {
    let rows = read_cases(&dir.join(CASES_CSV))?;
    let report = read_json(&dir.join(REPORT_JSON))?;
    let sidecar = std::fs::read_to_string(dir.join("aero_table.json")).ok().and_then(|t| serde_json::from_str::<Value>(&t).ok());
    let workdir = find_workdir(dir);
    // The mesh statistics: the files of the mesh directories (they hold the bands), else the report. A RANS run has one mesh per
    // Mach number: `mesh-M<mach>/` directories and `mach_meshes` in the report (`CfdReport::mach_meshes`: `mach`, `mesh_hash`,
    // `nodes`, `cells`, `cached`, `stats`), and its top-level `mesh_stats` describes the mesh of the largest Mach number only. The
    // single mesh of an Euler run is `mesh/`.
    let read_stats = |p: PathBuf| std::fs::read_to_string(p).ok().and_then(|t| serde_json::from_str::<Value>(&t).ok());
    let single_file = workdir.as_ref().and_then(|w| read_stats(w.join("mesh").join("mesh_stats.json")));
    let from_report = report.get("mesh_stats").filter(|v| v.is_object()).cloned();
    let mut per_mach: BTreeMap<i64, (f64, Vec<Value>)> = BTreeMap::new();
    if let Some(w) = &workdir {
        for e in std::fs::read_dir(w).into_iter().flatten().flatten() {
            let name = e.file_name().to_string_lossy().into_owned();
            if let (Some(m), Some(st)) = (mach_of_mesh_dir(&name), read_stats(e.path().join("mesh_stats.json"))) {
                per_mach.entry(mach_key(m)).or_insert((m, Vec::new())).1.push(st);
            }
        }
    }
    for e in report.get("mach_meshes").and_then(Value::as_array).into_iter().flatten() {
        if let (Some(m), Some(st)) = (json_f64(e, "mach"), e.get("stats").filter(|v| v.is_object())) {
            // the cell count of the entry is the one of the mesh (the same as `stats.cells`)
            let mut st = st.clone();
            if let (Some(c), Some(o)) = (e.get("cells").and_then(Value::as_u64), st.as_object_mut()) {
                o.entry("cells").or_insert(Value::from(c));
            }
            per_mach.entry(mach_key(m)).or_insert((m, Vec::new())).1.push(st);
        }
    }
    let all_stats: Vec<&Value> = per_mach.values().flat_map(|(_, v)| v.iter()).chain(single_file.iter()).chain(from_report.iter()).collect();
    let Some(stats) = all_stats.iter().copied().find(|s| s.get("size_factor").and_then(Value::as_f64).is_some()) else {
        bail!(
            "[IY-O045] cfd-gci: {} records no size_factor of the mesh (neither a mesh_stats.json of the mesh directories nor `mesh_stats` or `mach_meshes` of {REPORT_JSON}): the output has no size_factor record; rebuild this level with `ignisyeet aero --force`",
            dir.display()
        );
    };
    let size_factor = stats.get("size_factor").and_then(Value::as_f64).unwrap();
    let top: Vec<&Value> = single_file.iter().chain(from_report.iter()).collect();
    let cells = top.iter().find_map(|s| s.get("cells").and_then(Value::as_u64)).or_else(|| report.get("mesh_cells").and_then(Value::as_u64)).unwrap_or(0);
    let bands = top.iter().map(|s| bands_of(s)).find(|b| !b.is_empty()).unwrap_or_default();
    let mach_meshes: Vec<MachMesh> = per_mach
        .values()
        .map(|(m, list)| MachMesh {
            mach: *m,
            cells: list.iter().find_map(|s| s.get("cells").and_then(Value::as_u64)).unwrap_or(0),
            bands: list.iter().map(bands_of).find(|b| !b.is_empty()).unwrap_or_default(),
        })
        .collect();
    // the problem
    let cases: BTreeSet<String> = rows.iter().map(CaseRow::dir_name).collect();
    let far_field = workdir.as_ref().and_then(|w| {
        let mut m = BTreeMap::new();
        for e in std::fs::read_dir(w).ok()?.flatten() {
            let name = e.file_name().to_string_lossy().into_owned();
            if name.starts_with("mesh") && e.path().is_dir() {
                if let Some(p) = std::fs::read_to_string(e.path().join("params.json")).ok().and_then(|t| serde_json::from_str::<Value>(&t).ok()) {
                    m.insert(name, far_field_text(&p)?);
                }
            }
        }
        (!m.is_empty()).then_some(m)
    });
    let solver_settings = workdir.as_ref().and_then(|w| {
        let m: BTreeMap<String, String> =
            cases.iter().filter_map(|c| std::fs::read_to_string(w.join(c).join("case.cfg")).ok().map(|t| (c.clone(), solver_digest(&t)))).collect();
        (!m.is_empty()).then_some(m)
    });
    // The fin-tip edge refinement of the mesh of each Mach number (`tip_refinement` of its statistics): refined only when a
    // record says `applied`; a fallback, `not_applicable` and no record are meshes without it.
    let tip_refined: BTreeMap<String, bool> = per_mach
        .values()
        .map(|(m, list)| {
            let applied = list.iter().any(|s| s.pointer("/tip_refinement/status").and_then(Value::as_str) == Some("applied"));
            (format!("{m}"), applied)
        })
        .collect();
    // The near-wake box of the mesh of each Mach number (`wake_refinement` of its statistics), by the same rule.
    let wake_refined: BTreeMap<String, bool> = per_mach
        .values()
        .map(|(m, list)| {
            let applied = list.iter().any(|s| s.pointer("/wake_refinement/status").and_then(Value::as_str) == Some("applied"));
            (format!("{m}"), applied)
        })
        .collect();
    let problem = ProblemFingerprint {
        family_hash: report.get("family_hash").and_then(Value::as_str).map(str::to_string),
        cases,
        far_field,
        solver_settings,
        descriptors: descriptor_text(&report, sidecar.as_ref()),
        tip_refined,
        wake_refined,
    };
    let info = LevelInfo { label: dir.display().to_string(), size_factor, cells, bands, mach_meshes, problem };
    Ok(Level { info, rows, workdir, report })
}

// ---------------------------------------------------------------------------------------------------------------------
// Quantities and their iterative uncertainty

fn read_done(level: &Level, row: &CaseRow) -> Option<CaseResult> {
    let p = level.workdir.as_ref()?.join(row.dir_name()).join("done.json");
    serde_json::from_str(&std::fs::read_to_string(p).ok()?).ok()
}

fn series<'a>(c: &'a Classification, names: &[&str]) -> Option<&'a CoefficientEvidence> {
    names.iter().find_map(|n| c.coefficients.iter().find(|k| k.name == *n))
}

/// Uncertainty over |mean| of a series.
fn relative(c: &Classification, names: &[&str]) -> Result<f64, String> {
    let k = series(c, names).ok_or_else(|| format!("the classification of the case has no {} series", names[0]))?;
    match (k.uncertainty, k.mean) {
        (Some(u), Some(m)) if u.is_finite() && m.is_finite() && m != 0.0 => Ok(u / m.abs()),
        _ => Err(format!("the uncertainty of the {} series is not defined", k.name)),
    }
}

/// Uncertainty over |mean| of a column of the case's `history.csv` that the classification does not judge (the force on one
/// marker), by the estimator of the classification ([`cfd::convergence::column_evidence`]: the same rows, window and horizon).
fn column_relative(level: &Level, row: &CaseRow, class: &Classification, column: &str) -> Result<f64, String> {
    let dir = level.workdir.as_ref().ok_or("the work directory of the run is not there")?.join(row.dir_name());
    let h = cfd::history::History::read(&dir.join("history.csv")).map_err(|e| format!("the history of the case cannot be read ({e:#})"))?;
    let k = cfd::convergence::column_evidence(&h, column, class, &cfd::convergence::Criteria::default())
        .ok_or_else(|| format!("the history of the case has no usable {column} column"))?;
    match (k.uncertainty, k.mean) {
        (Some(u), Some(m)) if u.is_finite() && m.is_finite() && m != 0.0 => Ok(u / m.abs()),
        _ => Err(format!("the uncertainty of {column} is not defined")),
    }
}

/// The convergence of a case as the gates read it: as for the nodes of the table ([`cfd::quality::case_status`]), the worse of
/// the classification (`convergence`) and what the runner accepted the case as (`status`, `rans_verdict`). A case is converged
/// only when both say so.
fn state_of(row: &CaseRow) -> CaseState {
    use aero::quality::Convergence;
    if row.status == "failed" {
        return CaseState::NoResult(format!("the case failed, classified {}", if row.convergence.is_empty() { "unknown" } else { &row.convergence }));
    }
    if row.convergence.is_empty() {
        return CaseState::NotConverged("unclassified (the output has no convergence record of the case)".into());
    }
    let Some(class) = Convergence::ALL.into_iter().find(|c| c.name() == row.convergence) else {
        return CaseState::NotConverged(row.convergence.clone());
    };
    // Accepted with a stalled residual or as a limit cycle, or kept without converging (`accepted`, RANS `not_converged`).
    let accepted = match (row.status.as_str(), row.rans_verdict.as_str()) {
        ("converged", _) => Convergence::Converged,
        (_, "stalled") => Convergence::Stalled,
        (_, "limit_cycle") => Convergence::LimitCycle,
        _ => Convergence::Unfinished,
    };
    if class == Convergence::Converged && accepted == Convergence::Converged {
        CaseState::Converged
    } else if class.rank() >= accepted.rank() {
        CaseState::NotConverged(class.name().to_string())
    } else {
        let verdict = if row.rans_verdict.is_empty() { String::new() } else { format!(", rans_verdict {}", row.rans_verdict) };
        CaseState::NotConverged(format!("{} (status {}{verdict}, classified {})", accepted.name(), row.status, class.name()))
    }
}

fn sample(value: Option<f64>, state: CaseState, rel: Result<f64, String>) -> Sample {
    match value {
        None => {
            // A failed case has no value and says why (the classification of the history it left); any other case did not
            // report this quantity.
            let state = if matches!(state, CaseState::NoResult(_)) { state } else { CaseState::NoResult("not reported".into()) };
            Sample { value: f64::NAN, state, iterative: Iterative::Unavailable("no value".into()) }
        }
        Some(v) => Sample { value: v, state, iterative: rel.map_or_else(Iterative::Unavailable, |r| Iterative::Known(r * v.abs())) },
    }
}

fn key(q: &str, spec: &CaseSpec) -> QuantityKey {
    QuantityKey { quantity: q.into(), mach: spec.mach, alpha_deg: Some(spec.alpha_deg), beta_deg: spec.beta_deg, roll_hat: spec.roll_hat }
}

/// Identity of a quantity across levels.
fn id_of(k: &QuantityKey) -> String {
    format!(
        "{}|{}|{:?}|{}|{}",
        k.quantity,
        mach_key(k.mach),
        k.alpha_deg.map(|a| (a * 1e6).round() as i64),
        (k.beta_deg * 1e6).round(),
        (k.roll_hat * 1e9).round()
    )
}

/// The samples of one level, by quantity identity.
fn level_samples(level: &Level) -> BTreeMap<String, (QuantityKey, Sample)> {
    let mut out: BTreeMap<String, (QuantityKey, Sample)> = BTreeMap::new();
    let mut put = |k: QuantityKey, s: Sample| {
        out.insert(id_of(&k), (k, s));
    };
    let axial: BTreeMap<(i64, i64), (Option<f64>, Option<f64>)> = level
        .report
        .get("axial_breakdown")
        .and_then(Value::as_array)
        .map(|a| {
            a.iter()
                .filter_map(|e| {
                    Some((
                        (mach_key(json_f64(e, "mach")?), (json_f64(e, "alpha_deg")? * 1e6).round() as i64),
                        (json_f64(e, "cfd_wall_ca"), json_f64(e, "cfd_base_ca")),
                    ))
                })
                .collect()
        })
        .unwrap_or_default();
    let mut pitch: BTreeMap<i64, Vec<&CaseRow>> = BTreeMap::new();
    for row in &level.rows {
        let state = state_of(row);
        let done = read_done(level, row);
        let cls = done.as_ref().map(|d| &d.convergence);
        let rel = |names: &[&str]| -> Result<f64, String> {
            match cls {
                Some(c) => relative(c, names),
                None => Err("the done.json of the case is missing".into()),
            }
        };
        let k = |q: &str| key(q, &row.spec);
        // the axial force of the table: its uncertainty is that of CFx where CFx is what the table takes
        // (a RANS case takes the wall part when the base is the model's: the force on the wall marker, from the history of the case)
        let part = |column: &str| match &done {
            Some(d) => column_relative(level, row, &d.convergence, column),
            None => Err("the done.json of the case is missing".to_string()),
        };
        let ca_rel = || match done.as_ref().and_then(|d| d.axial) {
            Some(a) if !a.base_in_cfx && !a.markers_missing => part("CFx(wall)"),
            _ => rel(&["CFx", "CD"]),
        };
        put(k("ca_cfd"), sample(row.ca_cfd, state.clone(), ca_rel()));
        if row.spec.alpha_deg != 0.0 {
            put(k("cn"), sample(row.cn, state.clone(), rel(&["CFz", "CL"])));
            put(k("xcp"), sample(row.xcp, state.clone(), rel(&["xcp"])));
            let mom_rel = match (rel(&["CFz", "CL"]), rel(&["xcp"])) {
                (Ok(a), Ok(b)) => Ok((a * a + b * b).sqrt()),
                _ => rel(&["CMy"]),
            };
            put(k("nose_moment"), sample(row.nose_moment, state.clone(), mom_rel));
        }
        if let Some(&(wall, base)) = axial.get(&(mach_key(row.spec.mach), (row.spec.alpha_deg * 1e6).round() as i64)) {
            if row.spec.beta_deg == 0.0 && row.spec.roll_hat == 0.0 {
                put(k("ca_wall"), sample(wall, state.clone(), part("CFx(wall)")));
                put(k("ca_base"), sample(base, state.clone(), part("CFx(base)")));
                put(k("ca_total"), sample(wall.zip(base).map(|(w, b)| w + b), state.clone(), rel(&["CFx", "CD"])));
            }
        }
        if row.spec.beta_deg == 0.0 && row.spec.roll_hat == 0.0 && row.spec.alpha_deg != 0.0 && row.status != "combined" {
            pitch.entry(mach_key(row.spec.mach)).or_default().push(row);
        }
    }
    // per Mach number: the slope and the centre of pressure of the table at zero incidence
    for d in level.report.get("diagnostics").and_then(Value::as_array).into_iter().flatten() {
        let Some(m) = json_f64(d, "mach") else { continue };
        let rows = pitch.get(&mach_key(m)).cloned().unwrap_or_default();
        let state = if rows.is_empty() {
            CaseState::NoResult("no pitch-plane case at this Mach number".into())
        } else if let Some(bad) = rows.iter().map(|r| (r, state_of(r))).find(|(_, s)| *s != CaseState::Converged) {
            match bad.1 {
                CaseState::NoResult(w) => CaseState::NoResult(format!("case {}: {w}", bad.0.dir_name())),
                CaseState::NotConverged(w) => CaseState::NotConverged(format!("{} (case {})", w, bad.0.dir_name())),
                CaseState::Converged => unreachable!(),
            }
        } else {
            CaseState::Converged
        };
        let worst = |names: &[&str]| -> Result<f64, String> {
            let mut w = 0.0f64;
            for r in &rows {
                let done = read_done(level, r).ok_or_else(|| format!("the done.json of case {} is missing", r.dir_name()))?;
                w = w.max(relative(&done.convergence, names)?);
            }
            if rows.is_empty() {
                Err("no case".into())
            } else {
                Ok(w)
            }
        };
        let mk = |q: &str| QuantityKey { quantity: q.into(), mach: m, alpha_deg: None, beta_deg: 0.0, roll_hat: 0.0 };
        put(mk("cna"), sample(json_f64(d, "cna_pitch"), state.clone(), worst(&["CFz", "CL"])));
        put(mk("xcp_alpha0"), sample(json_f64(d, "xcp_pitch"), state, worst(&["xcp"])));
    }
    out
}

/// The levels and the quantities for [`assess_study`], in the order of the arguments.
fn build_inputs(levels: &[Level]) -> (Vec<LevelInfo>, Vec<QuantityInput>) {
    let per_level: Vec<BTreeMap<String, (QuantityKey, Sample)>> = levels.iter().map(level_samples).collect();
    let mut keys: BTreeMap<String, QuantityKey> = BTreeMap::new();
    for m in &per_level {
        for (id, (k, _)) in m {
            keys.entry(id.clone()).or_insert_with(|| k.clone());
        }
    }
    let rank = |q: &str| QUANTITY_ORDER.iter().position(|x| *x == q).unwrap_or(QUANTITY_ORDER.len());
    let mut ids: Vec<&String> = keys.keys().collect();
    ids.sort_by(|a, b| {
        let (ka, kb) = (&keys[*a], &keys[*b]);
        (rank(&ka.quantity), ka.mach, ka.alpha_deg.unwrap_or(f64::NEG_INFINITY), ka.beta_deg, ka.roll_hat)
            .partial_cmp(&(rank(&kb.quantity), kb.mach, kb.alpha_deg.unwrap_or(f64::NEG_INFINITY), kb.beta_deg, kb.roll_hat))
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let quantities = ids
        .into_iter()
        .map(|id| QuantityInput {
            key: keys[id].clone(),
            samples: per_level
                .iter()
                .map(|m| {
                    m.get(id).map(|(_, s)| s.clone()).unwrap_or(Sample {
                        value: f64::NAN,
                        state: CaseState::NoResult("the case is not in this level".into()),
                        iterative: Iterative::Unavailable("no case".into()),
                    })
                })
                .collect(),
        })
        .collect();
    (levels.iter().map(|l| l.info.clone()).collect(), quantities)
}

// ---------------------------------------------------------------------------------------------------------------------
// Output

fn sig(x: f64, digits: usize) -> String {
    if !x.is_finite() {
        return "-".into();
    }
    if x == 0.0 {
        return "0".into();
    }
    let e = x.abs().log10().floor() as i32;
    if (-3..=5).contains(&e) {
        format!("{:.*}", (digits as i32 - 1 - e).max(0) as usize, x)
    } else {
        format!("{:.*e}", digits - 1, x)
    }
}

fn pct_text(x: Option<f64>) -> String {
    x.map_or("-".into(), |g| sig(100.0 * g, 3))
}

fn csv_field(s: &str) -> String {
    if s.contains([',', '"', '\n']) {
        format!("\"{}\"", s.replace('"', "\"\""))
    } else {
        s.to_string()
    }
}

fn e10(x: f64) -> String {
    if x.is_finite() {
        format!("{x:.10e}")
    } else {
        String::new()
    }
}

fn p6(x: f64) -> String {
    if x.is_finite() {
        format!("{x:.6}")
    } else {
        String::new()
    }
}

fn gate_line(g: &GateResult) -> String {
    format!("  {} {:<14} {:<10} {}", g.gate.id(), g.gate.name(), g.verdict.name(), g.detail)
}

/// The text printed to standard output.
fn table_text(a: &Assessment) -> String {
    let mut s = String::new();
    s += &format!("Grid convergence index of {} levels (finest first)\n", a.levels.len());
    for (i, l) in a.levels.iter().enumerate() {
        let size = if l.has_mach_meshes() { format!("{} Mach meshes", l.mach_meshes.len()) } else { format!("{} cells", l.cells) };
        s += &format!("  L{}  size_factor {:<8} {:>12}  {}\n", i + 1, sig(l.size_factor, 4), size, l.label);
    }
    let fmt_r = |v: &[f64]| v.iter().map(|r| format!("{r:.3}")).collect::<Vec<_>>().join(" ");
    let per_mach = a.meshes.iter().any(|m| m.mach.is_some());
    if let Some(first) = a.meshes.first() {
        s += &format!("  refinement ratios: nominal {}", fmt_r(&first.ratios.nominal));
        if per_mach {
            s += "; measured from the cell count of the mesh of each Mach number:\n";
            for m in &a.meshes {
                let r = m.ratios.measured.as_ref().map_or("cell counts not recorded".to_string(), |r| fmt_r(r));
                s += &format!("    M {}: {r}\n", m.mach.unwrap_or(f64::NAN));
            }
        } else {
            match &first.ratios.measured {
                Some(m) => s += &format!(", measured {}\n", fmt_r(m)),
                None => s += ", measured: cell counts not recorded\n",
            }
        }
    }
    s += "\nGates of the levels\n";
    if !a.levels_gate.passed() {
        s += &gate_line(&a.levels_gate);
        s += "\n";
    }
    let multi = a.meshes.iter().any(|m| m.families.len() > 1);
    for (mi, m) in a.meshes.iter().enumerate() {
        for f in &m.families {
            if multi || per_mach {
                s += &format!(" triplet L{}-L{}{}\n", f.first_level + 1, f.first_level + 3, m.mach.map_or(String::new(), |x| format!(", mesh of M {x}")));
            }
            for g in &f.gates {
                // the same problem is the same for every mesh: say it once
                if mi > 0 && g.gate == Gate::G2 {
                    continue;
                }
                s += &gate_line(g);
                s += "\n";
            }
        }
    }
    if a.rows.is_empty() {
        s += "\nno quantity to assess\n";
    } else {
        s += "\nQuantities (p: observed order, nominal/measured ratios; GCI_fine: the reported GCI, the conservative rule of Oberkampf and Roy; GCI_Celik: the rule of Celik et al., computed only for an observed order of 0.5 to 3; both the larger of the two ratios, in percent of the finest-level value; GCI_fine abs: the reported GCI in the units of the quantity)\n";
        let mut lines: Vec<[String; 9]> = vec![[
            "quantity".into(),
            "case".into(),
            "f1".into(),
            "p".into(),
            "f_ext".into(),
            "GCI_fine %".into(),
            "GCI_fine abs".into(),
            "GCI_Celik %".into(),
            "result".into(),
        ]];
        for r in &a.rows {
            let t = &r.triplet;
            let p = |b: &cfd::gci::BasisResult| b.estimate.map_or("-".into(), |e| sig(e.p, 3));
            let p_text = match &t.measured {
                Some(m) => format!("{}/{}", p(&t.nominal), p(m)),
                None => p(&t.nominal),
            };
            let f_ext = if t.computed { t.nominal.estimate.map_or("-".into(), |e| sig(e.extrapolated, 5)) } else { "-".into() };
            let mut case = r.key.case_label();
            if multi {
                case += &format!(" [L{}-L{}]", t.first_level + 1, t.first_level + 3);
            }
            let result = match t.decisive_gate() {
                None if t.flags.is_empty() => "computed".to_string(),
                None => format!("computed ({})", t.flags.join(", ")),
                Some(g) => {
                    format!("not computed: {} {}{}", g.gate.id(), g.gate.name(), if g.reason.is_empty() { String::new() } else { format!(" ({})", g.reason) })
                }
            };
            let celik = if t.computed && !t.celik_in_range { NOT_COMPUTED_G6.to_string() } else { pct_text(t.gci_celik) };
            let abs = t.gci_fine.map_or("-".to_string(), |g| sig(g * t.values[0].abs(), 3));
            lines.push([r.key.quantity.clone(), case, sig(t.values[0], 5), p_text, f_ext, pct_text(t.gci_fine), abs, celik, result]);
        }
        let w: Vec<usize> = (0..9).map(|c| lines.iter().map(|l| l[c].chars().count()).max().unwrap_or(0)).collect();
        for l in &lines {
            let cells: Vec<String> =
                (0..9).map(|c| if c == 0 || c == 1 || c == 8 { format!("{:<w$}", l[c], w = w[c]) } else { format!("{:>w$}", l[c], w = w[c]) }).collect();
            s += &format!("  {}\n", cells.join("  ").trim_end());
        }
        let notes: Vec<&Row> = a.rows.iter().filter(|r| !r.triplet.computed).collect();
        if !notes.is_empty() {
            s += "\nNot computed\n";
            for r in notes.iter().take(40) {
                s += &format!("  {} {}: {}\n", r.key.quantity, r.key.case_label(), r.triplet.status().trim_start_matches("not computed: "));
            }
            if notes.len() > 40 {
                s += &format!("  ... and {} more (all of them are in the CSV and JSON output)\n", notes.len() - 40);
            }
        }
    }
    let (ok, all) = a.counts();
    s += &format!("\n{ok} of {all} quantities computed.\n{CONDITIONAL_STATEMENT}\n");
    s
}

/// The distinct warnings of all rows, a few per code.
fn warning_lines(a: &Assessment) -> Vec<String> {
    let mut by_code: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let mut gate_warnings: Vec<&String> =
        a.meshes.iter().flat_map(|m| m.families.iter()).flat_map(|f| f.gates.iter().flat_map(|g| g.warnings.iter())).collect();
    gate_warnings.extend(a.rows.iter().flat_map(|r| r.triplet.warnings.iter()));
    gate_warnings.extend(a.least_squares.iter().flat_map(|l| l.warnings.iter()));
    for w in gate_warnings {
        let code = w.split(']').next().unwrap_or("").to_string();
        let list = by_code.entry(code).or_default();
        if !list.contains(w) {
            list.push(w.clone());
        }
    }
    let mut out = Vec::new();
    for list in by_code.values() {
        out.extend(list.iter().take(3).cloned());
        if list.len() > 3 {
            let code = list[0].split(']').next().unwrap_or("");
            out.push(format!("{}] and {} more warnings of this kind (all of them are in the CSV and JSON output)", code, list.len() - 3));
        }
    }
    out
}

fn row_labels(r: &Row) -> String {
    r.labels.join(" ")
}

/// One CSV row per quantity and triplet. Percentages are in percent; the GCI, the extrapolated value and the errors are empty
/// where the GCI was not computed.
fn csv_text(a: &Assessment) -> Result<String> {
    let mut s = String::new();
    let mut head: Vec<String> = [
        "quantity",
        "case",
        "mach",
        "alpha_deg",
        "beta_deg",
        "roll_hat",
        "triplet",
        "levels",
        "size_factors",
        "f1",
        "f2",
        "f3",
        "u1",
        "u2",
        "u3",
        "eps21",
        "eps32",
        "R",
    ]
    .iter()
    .map(|h| h.to_string())
    .collect();
    for b in ["nominal", "measured"] {
        for c in BASIS_COLUMNS {
            head.push(format!("{c}_{b}"));
        }
    }
    for g in Gate::ALL {
        head.push(format!("{}_{}", g.id().to_lowercase(), g.name()));
    }
    head.extend(
        ["computed", "gci_fine_pct", "gci_fine_abs", "gci_celik_pct", "gci_celik_status", "result", "flags", "gate_details", "warnings"]
            .iter()
            .map(|h| h.to_string()),
    );
    head.extend(LS_COLUMNS.iter().map(|h| h.to_string()));
    s += &head.join(",");
    s += "\n";
    for r in &a.rows {
        let t = &r.triplet;
        let mut f: Vec<String> = vec![
            r.key.quantity.clone(),
            csv_field(&r.key.case_label()),
            r.key.mach.to_string(),
            r.key.alpha_deg.map_or(String::new(), |x| x.to_string()),
            r.key.beta_deg.to_string(),
            r.key.roll_hat.to_string(),
            format!("L{}-L{}", t.first_level + 1, t.first_level + 3),
            csv_field(&row_labels(r)),
            r.size_factors.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" "),
        ];
        f.extend(t.values.iter().map(|v| e10(*v)));
        f.extend(t.iterative.iter().map(|u| u.map_or(String::new(), e10)));
        let first = t.nominal.estimate.as_ref().or(t.measured.as_ref().and_then(|m| m.estimate.as_ref()));
        let (eps21, eps32) = (t.values[1] - t.values[0], t.values[2] - t.values[1]);
        f.push(e10(eps21));
        f.push(e10(eps32));
        f.push(first.map_or(e10(eps21 / eps32), |e| e10(e.ratio)));
        f.extend(basis_cells(Some(&t.nominal), t.computed, &a.criteria));
        f.extend(basis_cells(t.measured.as_ref(), t.computed, &a.criteria));
        f.extend(t.gates.iter().map(|g| g.verdict.name().to_string()));
        f.push(t.computed.to_string());
        f.push(t.gci_fine.map_or(String::new(), |g| e10(100.0 * g)));
        f.push(t.gci_fine.map_or(String::new(), |g| e10(g * t.values[0].abs())));
        f.push(t.gci_celik.map_or(String::new(), |g| e10(100.0 * g)));
        f.push(celik_status(t).to_string());
        f.push(csv_field(&t.status()));
        f.push(csv_field(&t.flags.join("; ")));
        f.push(csv_field(&t.gates.iter().map(|g| format!("{} {}: {}", g.gate.id(), g.verdict.name(), g.detail)).collect::<Vec<_>>().join(" | ")));
        f.push(csv_field(&t.warnings.join(" | ")));
        f.extend(ls_cells(a, r));
        // every record has the header's width, in every build
        if f.len() != head.len() {
            bail!("cfd-gci: the CSV row of {} {} has {} fields against {} in the header", r.key.quantity, r.key.case_label(), f.len(), head.len());
        }
        s += &f.join(",");
        s += "\n";
    }
    Ok(s)
}

/// The cells of the estimate of one refinement ratio in the CSV: exactly [`BASIS_COLUMNS`], whatever the
/// estimate is (a family without an estimate, or without cell counts, has empty cells). The GCI, the extrapolated value and the
/// errors are empty where the GCI was not computed, and the GCI of Celik et al. outside an observed order of 0.5 to 3.
fn basis_cells(b: Option<&cfd::gci::BasisResult>, computed: bool, criteria: &GciCriteria) -> Vec<String> {
    let width = BASIS_COLUMNS.len();
    let Some(b) = b else { return vec![String::new(); width] };
    let mut out = vec![p6(b.r21), p6(b.r32)];
    match &b.estimate {
        Some(e) => {
            let c = &e.conservative;
            let celik_ok = e.p >= criteria.order_min && e.p <= criteria.order_max;
            out.push(e10(e.p));
            let values = [
                (e.extrapolated, true),
                (100.0 * e.e_a, true),
                (100.0 * e.e_ext, true),
                (100.0 * e.gci_fine, celik_ok),
                (100.0 * e.gci_coarse, celik_ok),
                (c.fs, true),
                (c.p, true),
                (100.0 * c.gci_fine, true),
            ];
            out.extend(values.iter().map(|&(v, shown)| if computed && shown { e10(v) } else { String::new() }));
        }
        None => out.extend(vec![String::new(); width - 2]),
    }
    debug_assert_eq!(out.len(), width);
    out
}

/// `computed`, `not computed (G6)` (the row is computed, the observed order is outside the range of the GCI of Celik et al.) or
/// empty (the row is not computed).
fn celik_status(t: &cfd::gci::TripletResult) -> &'static str {
    match (t.computed, t.celik_in_range) {
        (true, true) => "computed",
        (true, false) => NOT_COMPUTED_G6,
        _ => "",
    }
}

fn gate_json(g: &GateResult) -> Value {
    json!({"gate": g.gate.id(), "name": g.gate.name(), "verdict": g.verdict.name(), "reason": g.reason, "detail": g.detail, "warnings": g.warnings})
}

/// An estimate as JSON; the GCI-related values only for a computed row.
fn basis_json(b: &cfd::gci::BasisResult, computed: bool, criteria: &GciCriteria) -> Value {
    let mut v = json!({"basis": b.basis, "r21": b.r21, "r32": b.r32, "error": b.error});
    if let Some(e) = &b.estimate {
        v["p"] = json!(e.p);
        v["R"] = json!(e.ratio);
        v["eps21"] = json!(e.eps21);
        v["eps32"] = json!(e.eps32);
        if computed {
            v["f_ext"] = json!(e.extrapolated);
            v["e_a"] = json!(e.e_a);
            v["e_ext"] = json!(e.e_ext);
            if e.p >= criteria.order_min && e.p <= criteria.order_max {
                v["gci_celik"] = json!(e.gci_fine);
                v["gci_celik_coarse"] = json!(e.gci_coarse);
            }
            v["fs"] = json!(e.conservative.fs);
            v["p_gci"] = json!(e.conservative.p);
            v["gci_fine"] = json!(e.conservative.gci_fine);
        }
    }
    v
}

fn json_value(a: &Assessment) -> Value {
    let (ok, all) = a.counts();
    let rows: Vec<Value> = a
        .rows
        .iter()
        .map(|r| {
            let t = &r.triplet;
            let mut v = json!({
                "quantity": r.key.quantity,
                "case": r.key.case_label(),
                "mach": r.key.mach,
                "alpha_deg": r.key.alpha_deg,
                "beta_deg": r.key.beta_deg,
                "roll_hat": r.key.roll_hat,
                "triplet": format!("L{}-L{}", t.first_level + 1, t.first_level + 3),
                "levels": r.labels,
                "size_factors": r.size_factors,
                "values": t.values,
                "iterative_uncertainty": t.iterative,
                "nominal": basis_json(&t.nominal, t.computed, &a.criteria),
                "measured": t.measured.as_ref().map(|m| basis_json(m, t.computed, &a.criteria)),
                "gates": t.gates.iter().map(gate_json).collect::<Vec<_>>(),
                "computed": t.computed,
                "gci_fine": t.gci_fine,
                "gci_fine_percent": t.gci_fine.map(|g| 100.0 * g),
                "gci_fine_abs": t.gci_fine.map(|g| g * t.values[0].abs()),
                "gci_celik": t.gci_celik,
                "gci_celik_percent": t.gci_celik.map(|g| 100.0 * g),
                "gci_celik_status": celik_status(t),
                "result": t.status(),
                "flags": t.flags,
                "warnings": t.warnings,
            });
            ls_json_fields(a, r, &mut v);
            v
        })
        .collect();
    let mut out = json!({
        "tool": "ignisyeet cfd-gci",
        "version": env!("CARGO_PKG_VERSION"),
        "statement": CONDITIONAL_STATEMENT,
        "method": {
            "order_and_extrapolation": "Celik, Ghia, Roache, Freitas, Coleman and Raad, J. Fluids Eng. 130 (2008) 078001",
            "celik": {"quantity": "gci_celik", "safety_factor": a.criteria.safety_factor, "order": "observed", "computed_for_order_in": [a.criteria.order_min, a.criteria.order_max]},
            "reported_rule": {
                "quantity": "gci_fine",
                "references": ["Oberkampf and Roy, Verification and Validation in Scientific Computing (2010), chapter 8 (discretization error)", "Roy and Oberkampf, Comput. Methods Appl. Mech. Eng. 200 (2011) 2131-2144"],
                "formal_order": a.criteria.formal_order,
                "close_when_within": a.criteria.conservative_tolerance,
                "when_close": {"safety_factor": a.criteria.safety_factor, "order": "observed"},
                "otherwise": {"safety_factor": a.criteria.conservative_safety_factor, "order": "min(max(order_min, observed), formal_order)", "order_min": a.criteria.conservative_order_min},
                "flag_above_fraction_of_f1": a.criteria.gci_unresolved,
            },
        },
        "criteria": a.criteria,
        "levels": a.levels,
        "gates": {"levels": gate_json(&a.levels_gate)},
        "meshes": a.meshes.iter().map(|m| json!({
            "mach": m.mach,
            "ratios": m.ratios,
            "triplets": m.families.iter().map(|f| json!({"triplet": format!("L{}-L{}", f.first_level + 1, f.first_level + 3), "levels": f.labels, "size_factors": f.size_factors, "gates": f.gates.iter().map(gate_json).collect::<Vec<_>>()})).collect::<Vec<_>>(),
        })).collect::<Vec<_>>(),
        "summary": {"quantities": all, "computed": ok, "not_computed": all - ok, "all_computed": a.all_computed(), "rows": a.rows.len()},
        "results": rows,
    });
    ls_json_top(a, &mut out);
    out
}

// ---------------------------------------------------------------------------------------------------------------------
// The least-squares estimate (Eça and Hoekstra 2014) in the outputs

/// The columns of the least-squares estimate in the CSV, after the columns of the triplet. They are filled on the row of the
/// finest triplet (L1-L3) of each quantity, which carries the value of the finest level; the other rows leave them empty.
const LS_COLUMNS: [&str; 9] = ["ls_u_pct", "ls_u_abs", "ls_p", "ls_fit", "ls_sigma", "ls_fs", "ls_phi0", "ls_result", "ls_flags"];

/// The least-squares estimate of the quantity of a row, on the row of its finest triplet only.
fn ls_of_row<'a>(a: &'a Assessment, r: &Row) -> Option<&'a cfd::gci::LsQuantity> {
    (r.triplet.first_level == 0).then(|| a.least_squares_of(&r.key)).flatten()
}

/// The CSV cells of [`LS_COLUMNS`] of a row: the numbers only where the estimate is computed.
fn ls_cells(a: &Assessment, r: &Row) -> Vec<String> {
    let Some(l) = ls_of_row(a, r) else { return vec![String::new(); LS_COLUMNS.len()] };
    let mut out = match l.estimate.as_ref().filter(|_| l.computed) {
        Some(e) => vec![
            e.u_fine_relative().map_or(String::new(), |u| e10(100.0 * u)),
            e10(e.u_fine()),
            e.p.map_or(String::new(), e10),
            e.selected.name(),
            e10(e.selected.sigma),
            e10(e.fs),
            e10(e.selected.phi0),
        ],
        None => vec![String::new(); LS_COLUMNS.len() - 2],
    };
    out.push(csv_field(&l.status()));
    out.push(csv_field(&l.flags.join("; ")));
    out
}

fn ls_fit_json(f: &cfd::gci::LsFit) -> Value {
    json!({"fit": f.name(), "phi0": f.phi0, "alpha": f.alpha, "alpha2": f.alpha2, "p": f.p, "sigma": f.sigma, "order_on_search_edge": f.at_bound})
}

/// The least-squares fields of a result row of the JSON (`null` on the rows of the coarser triplets), the detail of the estimate,
/// and the uncertainty to take by the precedence of the two estimators.
fn ls_json_fields(a: &Assessment, r: &Row, v: &mut Value) {
    let l = ls_of_row(a, r);
    let e = l.filter(|l| l.computed).and_then(|l| l.estimate.as_ref());
    v["ls_u_pct"] = json!(e.and_then(|e| e.u_fine_relative()).map(|u| 100.0 * u));
    v["ls_u_abs"] = json!(e.map(|e| e.u_fine()));
    v["ls_p"] = json!(e.and_then(|e| e.p));
    v["ls_fit"] = json!(e.map(|e| e.selected.name()));
    v["ls_sigma"] = json!(e.map(|e| e.selected.sigma));
    v["ls_fs"] = json!(e.map(|e| e.fs));
    v["ls_phi0"] = json!(e.map(|e| e.selected.phi0));
    v["ls_result"] = json!(l.map(|l| l.status()));
    v["ls_flags"] = json!(l.map(|l| &l.flags));
    v["least_squares"] = match l {
        None => Value::Null,
        Some(l) => {
            let est = l.estimate.as_ref().map(|e| {
                json!({
                    "basis": "cell size from the cell counts",
                    "h": e.h,
                    "values": e.values,
                    "power_law_fits": e.power_law.iter().map(ls_fit_json).collect::<Vec<_>>(),
                    "branch": e.branch.name(),
                    "p": e.p,
                    "candidates": e.candidates.iter().map(ls_fit_json).collect::<Vec<_>>(),
                    "selected": ls_fit_json(&e.selected),
                    "data_range": e.data_range,
                    "good_fit": e.good_fit,
                    "fs": e.fs,
                    "poor_fit_factor": e.poor_fit_factor,
                    "u_abs_by_level": if l.computed { json!(e.u) } else { Value::Null },
                })
            });
            json!({"computed": l.computed, "result": l.status(), "flags": l.flags, "warnings": l.warnings, "gates": l.gates.iter().map(gate_json).collect::<Vec<_>>(), "estimate": est, "error": l.error})
        }
    };
    v["preferred_uncertainty"] = match (r.triplet.first_level == 0).then(|| a.preferred(&r.key)).flatten() {
        Some(p) => json!({
            "source": p.source.name(),
            "percent": p.fraction.map(|f| 100.0 * f),
            "abs": p.abs,
            "fs": p.fs,
            "poor_fit": p.poor_fit,
            "poor_fit_factor": p.poor_fit_factor,
        }),
        None => Value::Null,
    };
}

/// The method, criteria and counts of the least-squares estimate in the JSON.
fn ls_json_top(a: &Assessment, out: &mut Value) {
    let c = &a.criteria.least_squares;
    out["method"]["least_squares"] = json!({
        "reference": "Eca and Hoekstra, J. Comput. Phys. 262 (2014) 104-130, doi:10.1016/j.jcp.2014.01.006",
        "quantity": "ls_u_abs (U of the finest level), ls_u_pct (percent of |f1|)",
        "levels_needed": c.min_levels,
        "cell_size": "from the cell counts of the mesh of the quantity, relative to the finest level",
        "fits": "phi0 + alpha h^p, phi0 + alpha h, phi0 + alpha h^2, phi0 + alpha1 h + alpha2 h^2, each unweighted and weighted (w proportional to 1/h)",
        "power_law_order_range": [c.order_min, c.order_max],
        "safety_factor": {"value": c.safety_factor, "when": format!("{} <= p < {} and sigma < Delta", c.order_min, c.reliable_order_max), "otherwise": c.safety_factor_poor},
        "uncertainty": "sigma < Delta: Fs |delta(h1)| + sigma + |f1 - fit(h1)|; otherwise 3 (sigma/Delta) (|delta(h1)| + sigma + |f1 - fit(h1)|)",
        "gates": "G1 to G4 over all levels; G4: every case converged and the iterative uncertainty at most iterative_fraction of Delta",
        "precedence": "where both are computed, the larger of the reported GCI (gci_fine_abs) and the least-squares uncertainty (ls_u_abs); otherwise the one that is computed (preferred_uncertainty, with its estimator, safety factor and poor-fit factor)",
        "flags": {"unresolved_above_fraction_of_f1": a.criteria.gci_unresolved, "poor_fit": "sigma >= Delta", "no_relative_form": "f1 = 0"},
        "exit_status": "summary.complete: every quantity has the GCI of its finest triplet or a least-squares uncertainty",
    });
    let (either, _) = a.counts_either();
    out["summary"]["least_squares_computed"] = json!(a.counts_least_squares());
    out["summary"]["either_computed"] = json!(either);
    out["summary"]["complete"] = json!(a.complete());
}

/// The block of the least-squares estimate printed after the table of the triplets.
fn ls_table_text(a: &Assessment) -> String {
    let need = a.criteria.least_squares.min_levels;
    let mut s = String::new();
    if a.least_squares.is_empty() {
        return s;
    }
    if a.levels.len() < need {
        s += &format!("\nLeast-squares uncertainty (Eça and Hoekstra 2014): needs at least {need} levels, {} given\n", a.levels.len());
        return s;
    }
    s += &format!(
        "\nLeast-squares uncertainty (Eça and Hoekstra 2014) of the finest level over all {} levels (gates G1-G4 over all levels; U: the uncertainty in percent of f1 and in the units of the quantity; p: the observed order of the power-law fit; fit: the fit that gives the error estimate; sigma: its standard deviation; Fs: the safety factor; phi0: its estimate of the exact value)\n",
        a.levels.len()
    );
    let mut lines: Vec<[String; 10]> = vec![[
        "quantity".into(),
        "case".into(),
        "f1".into(),
        "U %".into(),
        "U abs".into(),
        "p".into(),
        "fit".into(),
        "sigma".into(),
        "Fs".into(),
        "result".into(),
    ]];
    for l in &a.least_squares {
        let e = l.estimate.as_ref().filter(|_| l.computed);
        let f1 = l
            .estimate
            .as_ref()
            .map_or_else(|| a.finest_rows().find(|r| r.key == l.key).map_or("-".into(), |r| sig(r.triplet.values[0], 5)), |e| sig(e.values[0], 5));
        let result = if l.computed && l.flags.is_empty() {
            "computed".to_string()
        } else if l.computed {
            format!("computed ({})", l.flags.join(", "))
        } else {
            match l.gates.iter().find(|g| !g.passed()) {
                Some(g) => {
                    format!("not computed: {} {}{}", g.gate.id(), g.gate.name(), if g.reason.is_empty() { String::new() } else { format!(" ({})", g.reason) })
                }
                None => "not computed".to_string(),
            }
        };
        lines.push([
            l.key.quantity.clone(),
            l.key.case_label(),
            f1,
            e.and_then(|e| e.u_fine_relative()).map_or("-".into(), |u| sig(100.0 * u, 3)),
            e.map_or("-".into(), |e| sig(e.u_fine(), 3)),
            e.and_then(|e| e.p).map_or("-".into(), |p| sig(p, 3)),
            e.map_or("-".into(), |e| e.selected.name()),
            e.map_or("-".into(), |e| sig(e.selected.sigma, 3)),
            e.map_or("-".into(), |e| sig(e.fs, 3)),
            result,
        ]);
    }
    let w: Vec<usize> = (0..10).map(|c| lines.iter().map(|l| l[c].chars().count()).max().unwrap_or(0)).collect();
    for l in &lines {
        let cells: Vec<String> =
            (0..10).map(|c| if matches!(c, 0 | 1 | 6 | 9) { format!("{:<w$}", l[c], w = w[c]) } else { format!("{:>w$}", l[c], w = w[c]) }).collect();
        s += &format!("  {}\n", cells.join("  ").trim_end());
    }
    let notes: Vec<&cfd::gci::LsQuantity> = a.least_squares.iter().filter(|l| !l.computed).collect();
    if !notes.is_empty() {
        s += "\nLeast-squares estimate not computed\n";
        for l in notes.iter().take(40) {
            s += &format!("  {} {}: {}\n", l.key.quantity, l.key.case_label(), l.status().trim_start_matches("not computed: "));
        }
        if notes.len() > 40 {
            s += &format!("  ... and {} more (all of them are in the CSV and JSON output)\n", notes.len() - 40);
        }
    }
    let (either, n) = a.counts_either();
    s += &format!(
        "\n{} of {n} quantities have a least-squares uncertainty; {either} of {n} have an uncertainty from either estimator. Where both are computed, take the larger.\n",
        a.counts_least_squares()
    );
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The report and the mesh directories of a RANS run with one mesh per Mach number, written by the types of the cfd crate
    /// (`CfdReport`, `MachMesh`, `cfd::mesh::mesh_slot`), are read as the run writes them.
    #[test]
    fn the_report_of_a_rans_run_with_one_mesh_per_mach_number_is_read_as_the_run_writes_it() {
        use crate::test_tmp::TempDir;
        let td = TempDir::new("gci_unit_permach");
        let band = |name: &str, from: f64, to: Option<f64>, median: f64| cfd::size_bands::SizeBand {
            name: name.into(),
            from_m: from,
            to_m: to,
            cells: 10,
            median_m: Some(median),
            p90_m: Some(2.0 * median),
        };
        let stats = |cells: usize, k: f64| cfd::mesh::MeshStats {
            nodes: cells / 5,
            cells,
            size_factor: 0.794,
            bl_layers: 42,
            size_bands: vec![
                band("0..T", 0.0, Some(0.005), 2.0e-4 * k),
                band("T..0.1L", 0.005, Some(0.03), 1.0e-3 * k),
                band("0.1L..L", 0.03, None, 6.0e-3 * k),
            ],
            ..Default::default()
        };
        let machs = [(1.293, 500usize, 1.25), (1.832, 900, 1.0)];
        let report = cfd::CfdReport {
            family_hash: Some("00aa11bb22cc33dd".into()),
            mesh_nodes: 180,
            mesh_cells: 900,
            mesh_stats: Some(stats(900, 1.0)),
            mach_meshes: machs
                .iter()
                .map(|&(mach, cells, k)| cfd::MachMesh { mach, mesh_hash: format!("h{cells}"), nodes: cells / 5, cells, cached: false, stats: stats(cells, k) })
                .collect(),
            ..Default::default()
        };
        std::fs::write(td.join("cfd_report.json"), serde_json::to_string_pretty(&report).unwrap()).unwrap();
        std::fs::write(td.join("cfd_cases.csv"), "mach,alpha_deg,status,cn_raw,ca_cfd,nose_moment_raw,xcp_raw_m\n1.832,2,converged,0.4,0.27,0.09,0.23\n")
            .unwrap();
        for &(mach, cells, k) in &machs {
            let d = td.join("cfd").join(cfd::mesh::mesh_slot(cfd::FlowModel::Rans, mach));
            std::fs::create_dir_all(&d).unwrap();
            std::fs::write(d.join("mesh_stats.json"), serde_json::to_string(&stats(cells, k)).unwrap()).unwrap();
            std::fs::write(
                d.join("params.json"),
                r#"{"farfield_radius": 6.0, "center_x": 0.15, "length": 0.3, "domain": "half", "kind": "cad", "symmetry": true}"#,
            )
            .unwrap();
        }
        // from the mesh directories and the report
        let l = read_level(&td).unwrap();
        assert_eq!(l.info.size_factor, 0.794);
        assert_eq!(l.info.cells, 900, "the top-level mesh_stats is the mesh of the largest Mach number");
        let seen: Vec<(f64, u64, usize)> = l.info.mach_meshes.iter().map(|m| (m.mach, m.cells, m.bands.len())).collect();
        assert_eq!(seen, [(1.293, 500, 3), (1.832, 900, 3)]);
        assert_eq!(l.info.mesh_for(Some(1.293)).1[1].median_m, Some(1.25e-3));
        assert_eq!(
            l.info.problem.far_field.as_ref().map(|m| m.keys().cloned().collect::<Vec<_>>()),
            Some(vec!["mesh-M1.293".to_string(), "mesh-M1.832".to_string()])
        );
        assert_eq!(l.info.problem.family_hash.as_deref(), Some("00aa11bb22cc33dd"));
        // from the report alone
        std::fs::remove_dir_all(td.join("cfd").join("mesh-M1.293")).unwrap();
        std::fs::remove_dir_all(td.join("cfd").join("mesh-M1.832")).unwrap();
        let l = read_level(&td).unwrap();
        let seen: Vec<(f64, u64, usize)> = l.info.mach_meshes.iter().map(|m| (m.mach, m.cells, m.bands.len())).collect();
        assert_eq!(seen, [(1.293, 500, 3), (1.832, 900, 3)]);
        // an Euler report has no per-Mach list
        let euler = cfd::CfdReport { mesh_cells: 900, mesh_stats: Some(stats(900, 1.0)), ..Default::default() };
        std::fs::write(td.join("cfd_report.json"), serde_json::to_string_pretty(&euler).unwrap()).unwrap();
        let l = read_level(&td).unwrap();
        assert!(l.info.mach_meshes.is_empty() && l.info.cells == 900 && l.info.bands.len() == 3);
    }

    #[test]
    fn the_solver_digest_ignores_the_warm_start_lines_and_comments() {
        let a = "SOLVER= EULER\nRESTART_SOL= NO\nMACH_NUMBER= 2.0\nMESH_FILENAME= ../mesh.su2\n% a comment\n";
        let b = "SOLVER= EULER\nRESTART_SOL= YES\nSOLUTION_FILENAME= ../m1/restart.dat\nMACH_NUMBER= 2.0\nMESH_FILENAME= mesh.su2\n";
        let c = "SOLVER= EULER\nRESTART_SOL= NO\nMACH_NUMBER= 2.1\nMESH_FILENAME= mesh.su2\n";
        assert_eq!(solver_digest(a), solver_digest(b));
        assert_ne!(solver_digest(a), solver_digest(c));
    }

    #[test]
    fn numbers_are_printed_with_significant_digits() {
        assert_eq!(sig(0.40384, 5), "0.40384");
        assert_eq!(sig(123.456, 4), "123.5");
        assert_eq!(sig(1.5e-7, 3), "1.50e-7");
        assert_eq!(sig(f64::NAN, 3), "-");
        assert_eq!(csv_field("a,b"), "\"a,b\"");
        assert_eq!(csv_field("say \"x\""), "\"say \"\"x\"\"\"");
    }

    #[test]
    fn relative_uncertainty_needs_a_mean() {
        let c = Classification {
            coefficients: vec![
                CoefficientEvidence { name: "CFz".into(), mean: Some(-0.4), uncertainty: Some(0.002), ..Default::default() },
                CoefficientEvidence { name: "xcp".into(), mean: Some(0.0), uncertainty: Some(0.002), ..Default::default() },
            ],
            ..Default::default()
        };
        assert!((relative(&c, &["CFz", "CL"]).unwrap() - 0.005).abs() < 1e-15);
        assert!(relative(&c, &["xcp"]).is_err());
        assert!(relative(&c, &["CFx", "CD"]).unwrap_err().contains("no CFx series"));
    }

    /// The series names the reader looks for (`CFz`, `CFx`, `xcp`) are the ones the classifier writes into `done.json`, on the
    /// real SU2 histories of the convergence fixtures.
    #[test]
    fn the_series_of_a_real_classification_are_the_ones_the_reader_looks_for() {
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../cfd/tests/data/convergence");
        for (file, rans) in [("euler_converged.csv", false), ("rans_converged.csv", true)] {
            let h = cfd::history::History::read(&dir.join(file)).unwrap_or_else(|e| panic!("{file}: {e}"));
            let run = cfd::convergence::Run {
                window: if rans { 200 } else { 60 },
                budget: 3000,
                kind: cfd::history::StabilityKind::Pitch,
                length_ratio: 10.0,
                reference: Default::default(),
                target: None,
                aborted_diverging: false,
            };
            let c = cfd::convergence::classify(&h, h.rows.len(), &run, &cfd::convergence::Criteria::default());
            let back: Classification = serde_json::from_str(&serde_json::to_string(&c).unwrap()).unwrap();
            for names in [&["CFz", "CL"][..], &["CFx", "CD"], &["xcp"]] {
                let r = relative(&back, names).unwrap_or_else(|e| panic!("{file}: {e}"));
                assert!(r.is_finite() && r > 0.0 && r < 0.1, "{file} {names:?}: relative uncertainty {r}");
            }
        }
    }

    #[test]
    fn a_failed_case_has_no_result_and_an_unclassified_one_is_not_converged() {
        let row = |status: &str, conv: &str| CaseRow {
            spec: CaseSpec::new(2.0, 2.0),
            status: status.into(),
            convergence: conv.into(),
            rans_verdict: String::new(),
            cn: None,
            ca_cfd: None,
            nose_moment: None,
            xcp: None,
        };
        assert!(matches!(state_of(&row("failed", "diverged")), CaseState::NoResult(w) if w.contains("diverged")));
        assert_eq!(state_of(&row("converged", "converged")), CaseState::Converged);
        assert!(matches!(state_of(&row("converged", "")), CaseState::NotConverged(w) if w.contains("unclassified")));
        assert!(matches!(state_of(&row("unconverged", "stalled")), CaseState::NotConverged(w) if w == "stalled"));
    }

    #[test]
    fn a_case_the_runner_did_not_accept_as_converged_is_not_converged_for_the_gates_whatever_its_class() {
        let row = |status: &str, conv: &str, verdict: &str| CaseRow {
            spec: CaseSpec::new(2.375, -4.0),
            status: status.into(),
            convergence: conv.into(),
            rans_verdict: verdict.into(),
            cn: None,
            ca_cfd: None,
            nose_moment: None,
            xcp: None,
        };
        let not = |r: &CaseRow| match state_of(r) {
            CaseState::NotConverged(w) => w,
            s => panic!("{s:?}"),
        };
        // A RANS case accepted with a stalled residual whose history is classified converged: stalled.
        assert_eq!(not(&row("unconverged", "converged", "stalled")), "stalled (status unconverged, rans_verdict stalled, classified converged)");
        assert!(not(&row("unconverged", "converged", "limit_cycle")).starts_with("limit_cycle (status unconverged"));
        assert!(not(&row("accepted", "converged", "not_converged")).starts_with("unfinished (status accepted, rans_verdict not_converged"));
        // An Euler case kept without reaching the residual target (no verdict): unfinished.
        assert_eq!(not(&row("accepted", "converged", "")), "unfinished (status accepted, classified converged)");
        // The worse of the two: a class worse than the verdict stays, a verdict worse than the class decides.
        assert_eq!(not(&row("unconverged", "limit_cycle", "stalled")), "limit_cycle");
        assert!(not(&row("unconverged", "unfinished", "stalled")).starts_with("stalled (status unconverged"));
        assert_eq!(state_of(&row("converged", "converged", "converged")), CaseState::Converged);
    }
}
