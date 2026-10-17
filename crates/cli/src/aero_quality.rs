// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Provenance and quality of the aerodynamics a run used.
//!
//! * [`stamp`] records how a table was made in its sidecar (method, version, commit, cache key) and marks the nodes of a
//!   component-model table (Barrowman, panel method) as `model`;
//! * [`json`] is the `aero_quality` object of `summary.json`, `dispersion_meta.json` and `dispersion_summary.json`: what
//!   the lookups of the flight (of all runs of a dispersion study) used, by the quality map of the table;
//! * [`findings`] turns the same statistics into the entries of the `warnings` array and into the reason for exit status 3
//!   (`IY-O034`: lookups used nodes of CFD cases that did not converge).
//!
//! A table without a quality map (an external table, a sidecar of an older version) has unknown quality: the object says
//! so and nothing is reported or refused.

use aero::quality::{Convergence, Origin, Provenance};
use aero::table::{Extent, QualityStats};
use aero::AeroTable;
use serde_json::{json, Value};

/// Start of the exit-status-3 message of results that must not be used (as in `main`).
const NOT_USABLE: &str = "RESULTS NOT USABLE";

/// The commit the program was built from (None when it was built without one).
pub fn commit() -> Option<String> {
    let c = env!("IGNISYEET_COMMIT");
    (c != "unknown").then(|| c.to_string())
}

/// Records how `table` was made in its sidecar: the method (`barrowman`, `panel` or `cfd`), the program version and
/// commit, and the cache key. A component-model table also gets its quality map (every node `model`); the quality map of
/// a CFD table was built with the table.
pub fn stamp(table: &mut AeroTable, method: &str) {
    let mut p = table.meta.provenance.take().unwrap_or_default();
    p.method = method.to_string();
    p.ignisyeet_version = env!("CARGO_PKG_VERSION").to_string();
    p.ignisyeet_commit = commit();
    p.config_hash = table.meta.source_hash.clone();
    table.meta.provenance = Some(p);
    if method != "cfd" {
        table.set_model_quality();
    }
}

/// The provenance of a table as recorded in its sidecar (None: not recorded).
pub fn recorded(table: &AeroTable) -> Option<&Provenance> {
    table.meta.provenance.as_ref()
}

fn num(v: f64) -> Value {
    if v.is_finite() {
        json!(v)
    } else {
        Value::Null
    }
}

fn extent(e: &Extent, with_count: bool) -> Value {
    let mut o = json!({ "mach": [num(e.mach_min), num(e.mach_max)], "alpha_deg_max": num(e.alpha_max_deg) });
    if with_count {
        o["lookups"] = json!(e.lookups);
    }
    o
}

/// `null` for an empty class of lookups.
fn class(e: &Extent) -> Value {
    if e.lookups == 0 {
        Value::Null
    } else {
        extent(e, true)
    }
}

/// The `aero_quality` object. `method` is the configured `aero.method`.
///
/// * `known`: the table has a quality map. Without one (an external table, an older sidecar) only `known`, `method` and the
///   recorded `provenance` are given; `nodes_converged` and `within_hull` are `null`.
/// * `by_origin`, `by_status`: the lookups by the doubtful-most node of their interpolation stencil: its origin
///   (`model`, `computed`, `interpolated`, `empirical`, `extrapolated`) and the worst convergence status of the CFD cases
///   behind the nodes (`none`: no case, a component model). Every lookup is in one class of each.
/// * `extrapolated`, `unconverged`, `unverified`: the lookups that used nodes outside the computed Mach range, nodes of a
///   case known not to be converged, and nodes of a case of unknown convergence (and of no case known not to be
///   converged), with their Mach and angle extent; `null` when there were none.
/// * `nodes_converged`: no lookup used a node of a case known not to be converged (false: the run exits with status 3).
/// * `within_hull`: no lookup used an extrapolated node.
pub fn json(stats: &QualityStats, table: &AeroTable, method: &str) -> Value {
    let hull = serde_json::to_value(table.meta.computed_hull).unwrap_or(Value::Null);
    let prov = serde_json::to_value(recorded(table)).unwrap_or(Value::Null);
    if !stats.known {
        return json!({ "known": false, "method": method, "provenance": prov, "nodes_converged": null, "within_hull": null });
    }
    let by_origin: serde_json::Map<String, Value> = Origin::ALL.iter().map(|&o| (o.name().to_string(), json!(stats.origin(o)))).collect();
    let mut by_status = serde_json::Map::new();
    by_status.insert("none".into(), json!(stats.by_status[0]));
    for c in Convergence::ALL {
        by_status.insert(c.name().to_string(), json!(stats.status(c)));
    }
    json!({
        "known": true,
        "method": method,
        "provenance": prov,
        "computed_hull": hull,
        "lookups": stats.lookups,
        "by_origin": by_origin,
        "by_status": by_status,
        "extent": extent(&stats.all, false),
        "extrapolated": class(&stats.extrapolated),
        "unconverged": class(&stats.unconverged),
        "unverified": class(&stats.unverified),
        "nodes_converged": stats.unconverged.lookups == 0,
        "within_hull": stats.extrapolated.lookups == 0,
    })
}

/// What the quality statistics of a run call for.
#[derive(Debug, Default, PartialEq)]
pub struct Findings {
    /// Entries of the `warnings` array (`IY-O550`, `IY-O551`, `IY-O552`).
    pub warnings: Vec<String>,
    /// The exit-status-3 reason (`IY-O034`): lookups used nodes of CFD cases known not to be converged.
    pub not_usable: Option<String>,
}

fn range_text(e: &Extent) -> String {
    format!("Mach {:.2} to {:.2}, |alpha| up to {:.1} deg", e.mach_min, e.mach_max, e.alpha_max_deg)
}

/// The warnings and the exit reason for the lookups of a run (`stats` from [`AeroTable::quality_stats`]).
pub fn findings(stats: &QualityStats, table: &AeroTable) -> Findings {
    let mut f = Findings::default();
    if !stats.known || stats.lookups == 0 {
        return f;
    }
    let total = stats.lookups;
    let n = stats.unconverged.lookups;
    if n > 0 {
        let classes: Vec<String> =
            Convergence::ALL.iter().filter(|c| c.is_unconverged() && stats.status(**c) > 0).map(|&c| format!("{} {}", stats.status(c), c.name())).collect();
        let body = format!(
            "{n} of {total} aero lookups used table nodes that depend on CFD cases that did not converge ({}; {}): the coefficients there carry an iterative \
             error the table does not bound; rerun those cases to convergence (more iterations, a smoother mesh) or keep the flight away from them, see \
             convergence in cfd_cases.csv and cfd_report.json",
            classes.join(", "),
            range_text(&stats.unconverged)
        );
        f.warnings.push(format!("[IY-O550] {body} (exit status 3, IY-O034)"));
        f.not_usable = Some(format!("{NOT_USABLE}: [IY-O034] {body}"));
    }
    let n = stats.extrapolated.lookups;
    if n > 0 {
        let computed =
            table.meta.computed_hull.and_then(|h| h.mach).map_or(String::new(), |m| format!("; the CFD cases cover Mach {:.2} to {:.2}", m[0], m[1]));
        f.warnings.push(format!(
            "[IY-O551] {n} of {total} aero lookups used table nodes outside the Mach range of the CFD cases ({}{computed}): the table holds the values of the \
             nearest computed Mach number there (CFD data is never extrapolated in Mach); add cases at those Mach numbers for the flight they matter in",
            range_text(&stats.extrapolated)
        ));
    }
    let n = stats.unverified.lookups;
    if n > 0 {
        f.warnings.push(format!(
            "[IY-O552] {n} of {total} aero lookups used table nodes of CFD cases whose convergence is unknown ({}): a case taken from a run that did not \
             classify convergence, or with too little history to judge it; delete their done.json in the CFD working directory and run aero again to solve and classify them",
            range_text(&stats.unverified)
        ));
    }
    f
}

#[cfg(test)]
mod tests {
    use super::*;
    use aero::quality::{NodeQuality, QualityMap};
    use aero::table::TableMeta;
    use aero::AeroCoeffs;

    /// Mach 0, 1, 2, 3 x alpha 0, 5, 10 with `f(mach index)` as the quality of the whole row.
    fn table(f: impl Fn(usize) -> NodeQuality) -> AeroTable {
        let meta = TableMeta {
            ref_area: 0.01,
            ref_diameter: 0.1,
            length: 1.5,
            machs: vec![0.0, 1.0, 2.0, 3.0],
            alphas_deg: vec![0.0, 5.0, 10.0],
            ..Default::default()
        };
        let mut t = AeroTable::from_fn(meta, |_, a| AeroCoeffs { cn: a.to_radians(), cna: 1.0, xcp: 1.0, ca_on: 0.5, ca_off: 0.5, ..Default::default() });
        t.set_quality(QualityMap::from_nodes((0..4).flat_map(|i| (0..3).map(move |_| i)).map(f)));
        t
    }

    #[test]
    fn stamp_records_the_method_and_marks_a_model_table() {
        let mut t = table(|_| NodeQuality::new(Origin::Computed, None));
        t.meta.source_hash = "0123456789abcdef".into();
        t.meta.quality = None;
        stamp(&mut t, "barrowman");
        let p = t.meta.provenance.as_ref().unwrap();
        assert_eq!((p.method.as_str(), p.ignisyeet_version.as_str(), p.config_hash.as_str()), ("barrowman", env!("CARGO_PKG_VERSION"), "0123456789abcdef"));
        assert_eq!(p.ignisyeet_commit, commit());
        assert!(t.meta.quality.as_ref().unwrap().codes().iter().all(|&c| c == NodeQuality::new(Origin::Model, None).code()));
        // A CFD table keeps the map the CFD stage built and the CFD record.
        let mut c = table(|_| NodeQuality::new(Origin::Computed, Some(Convergence::Converged)));
        c.meta.provenance = Some(Provenance { cfd: Some(Default::default()), ..Default::default() });
        stamp(&mut c, "cfd");
        assert!(c.meta.provenance.as_ref().unwrap().cfd.is_some() && c.meta.provenance.as_ref().unwrap().method == "cfd");
        assert!(c.meta.quality.as_ref().unwrap().codes().iter().all(|&q| q == NodeQuality::new(Origin::Computed, Some(Convergence::Converged)).code()));
    }

    #[test]
    fn a_table_without_a_map_reports_unknown_quality_and_no_findings() {
        let mut t = table(|_| NodeQuality::new(Origin::Model, None));
        t.meta.quality = None;
        t.lookup(0.5, 0.05);
        let s = t.quality_stats();
        let j = json(&s, &t, "table");
        assert_eq!((j["known"].as_bool(), j["method"].as_str()), (Some(false), Some("table")));
        assert!(j["nodes_converged"].is_null() && j["within_hull"].is_null() && j.get("by_origin").is_none());
        assert_eq!(findings(&s, &t), Findings::default());
    }

    #[test]
    fn findings_name_the_lookups_and_the_exit_reason() {
        // Row 1 (Mach 1) unfinished, row 2 (Mach 2) stalled, row 3 (Mach 3) extrapolated, row 0 converged.
        let t = table(|i| match i {
            1 => NodeQuality::new(Origin::Computed, Some(Convergence::Unfinished)),
            2 => NodeQuality::new(Origin::Interpolated, Some(Convergence::Stalled)),
            3 => NodeQuality::new(Origin::Extrapolated, Some(Convergence::Unknown)),
            _ => NodeQuality::new(Origin::Interpolated, Some(Convergence::Converged)),
        });
        t.lookup(0.3, 0.02); // rows 0-1: unfinished
        t.lookup(1.5, 0.02); // rows 1-2: stalled
        t.lookup(2.5, 0.02); // rows 2-3: stalled + extrapolated
        t.lookup(3.0, 0.02); // row 3 only: extrapolated, unknown
        let s = t.quality_stats();
        let f = findings(&s, &t);
        let why = f.not_usable.as_deref().unwrap();
        assert!(why.starts_with("RESULTS NOT USABLE: [IY-O034] 3 of 4 aero lookups used table nodes that depend on CFD cases that did not converge"), "{why}");
        assert!(why.contains("(1 unfinished, 2 stalled; Mach 0.30 to 2.50, |alpha| up to 1.1 deg)"), "{why}");
        let w = &f.warnings;
        assert_eq!(w.len(), 3, "{w:?}");
        assert!(w[0].starts_with("[IY-O550] 3 of 4 ") && w[0].ends_with("(exit status 3, IY-O034)"), "{}", w[0]);
        assert!(w[1].starts_with("[IY-O551] 2 of 4 aero lookups used table nodes outside the Mach range of the CFD cases (Mach 2.50 to 3.00"), "{}", w[1]);
        assert!(w[2].starts_with("[IY-O552] 1 of 4 "), "{}", w[2]);
        let j = json(&s, &t, "cfd");
        assert_eq!((j["nodes_converged"].as_bool(), j["within_hull"].as_bool(), j["known"].as_bool()), (Some(false), Some(false), Some(true)));
        assert_eq!(j["lookups"], 4);
        assert_eq!(j["by_origin"]["extrapolated"], 2);
        assert_eq!(j["by_status"]["unfinished"], 1);
        assert_eq!(j["by_status"]["stalled"], 2);
        assert_eq!(j["by_status"]["unknown"], 1);
        assert_eq!(j["unconverged"]["lookups"], 3);
        assert_eq!(j["extrapolated"]["mach"], json!([2.5, 3.0]));
        assert_eq!(j["unverified"]["lookups"], 1);
        assert_eq!(j["extent"]["mach"], json!([0.3, 3.0]));
    }

    #[test]
    fn converged_lookups_have_no_findings_and_a_clean_object() {
        let t = table(|_| NodeQuality::new(Origin::Interpolated, Some(Convergence::Converged)));
        t.lookup(0.5, 0.05);
        let s = t.quality_stats();
        assert_eq!(findings(&s, &t), Findings::default());
        let j = json(&s, &t, "cfd");
        assert_eq!((j["nodes_converged"].as_bool(), j["within_hull"].as_bool()), (Some(true), Some(true)));
        assert!(j["unconverged"].is_null() && j["extrapolated"].is_null() && j["unverified"].is_null());
        // No lookups: nothing to report.
        t.reset_out_of_range_stats();
        assert_eq!(findings(&t.quality_stats(), &t), Findings::default());
    }

    // ---- the whole run: sim and dispersion on a table whose quality map is known

    use crate::config::{AeroMethod, Config};
    use crate::test_tmp::TempDir;

    /// examples/sample.toml (Barrowman), output in a private temp directory.
    fn sample_config(tag: &str) -> (Config, TempDir) {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
        let mut cfg = Config::from_value(toml::from_str(include_str!("../../../examples/sample.toml")).unwrap(), Some(&dir)).unwrap();
        let td = TempDir::new(&format!("cli_aq_{tag}"));
        cfg.output.dir = td.to_path_buf();
        cfg.output.kml = false;
        (cfg, td)
    }

    /// Makes the table of the configuration an external table whose sidecar carries the quality `q(mach, alpha_deg)` of
    /// every node (None: the sidecar without the records, as an external table has it).
    fn external(cfg: &mut Config, td: &TempDir, q: Option<&dyn Fn(f64, f64) -> NodeQuality>) {
        let mut t = crate::prepare(cfg).unwrap().table;
        t.meta.provenance = None;
        t.meta.quality = None;
        if let Some(q) = q {
            let nodes: Vec<NodeQuality> = t.meta.machs.iter().flat_map(|&m| t.meta.alphas_deg.iter().map(move |&a| (m, a))).map(|(m, a)| q(m, a)).collect();
            t.set_quality(QualityMap::from_nodes(nodes));
        }
        t.meta.source_hash = "external".into();
        let path = td.join("external").join("aero_table.csv");
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        t.save(&path).unwrap();
        cfg.aero.method = AeroMethod::Table;
        cfg.aero.table = Some(path);
        cfg.output.dir = td.join("out");
    }

    fn read(cfg: &Config, name: &str) -> Value {
        serde_json::from_str(&std::fs::read_to_string(cfg.out_dir().join(name)).unwrap()).unwrap()
    }

    fn has(j: &Value, code: &str) -> bool {
        j["warnings"].as_array().unwrap().iter().any(|w| w.as_str().unwrap().starts_with(&format!("[IY-{code}]")))
    }

    const CONV: Option<Convergence> = Some(Convergence::Converged);

    #[test]
    fn sim_with_unconverged_nodes_on_the_flight_path_exits_3_and_says_so() {
        let (mut cfg, td) = sample_config("bad_node");
        // The sample flies from rest to Mach 1.54: the cases between Mach 0.8 and 1.2 are stalled.
        external(&mut cfg, &td, Some(&|m, _| NodeQuality::new(Origin::Interpolated, if (0.8..=1.2).contains(&m) { Some(Convergence::Stalled) } else { CONV })));
        let why = crate::run_sim(&cfg, None).unwrap().expect("unconverged CFD nodes were used");
        assert!(why.starts_with("RESULTS NOT USABLE: [IY-O034] "), "{why}");
        assert!(why.contains("aero lookups used table nodes that depend on CFD cases that did not converge") && why.contains("stalled"), "{why}");
        let j = read(&cfg, "summary.json");
        assert!(has(&j, "O550"), "{}", j["warnings"]);
        let q = &j["aero_quality"];
        assert_eq!((q["known"].as_bool(), q["nodes_converged"].as_bool(), q["method"].as_str()), (Some(true), Some(false), Some("table")));
        assert!(q["unconverged"]["lookups"].as_u64().unwrap() > 0 && q["by_status"]["stalled"].as_u64().unwrap() > 0);
        let (lo, hi) = (q["unconverged"]["mach"][0].as_f64().unwrap(), q["unconverged"]["mach"][1].as_f64().unwrap());
        assert!(lo >= 0.7 && hi <= 1.3 && lo < hi, "{lo} {hi}");
        assert_eq!(q["lookups"], q["by_origin"].as_object().unwrap().values().map(|v| v.as_u64().unwrap()).sum::<u64>());
        // The flight itself is not touched: the same table without the map flies identically.
        let flown = j["apogee"].as_f64().unwrap();
        let (mut plain, td2) = sample_config("bad_node_plain");
        external(&mut plain, &td2, None);
        assert_eq!(crate::run_sim(&plain, None).unwrap(), None);
        assert_eq!(read(&plain, "summary.json")["apogee"].as_f64().unwrap(), flown);
    }

    #[test]
    fn sim_off_the_bad_node_exits_0() {
        let (mut cfg, td) = sample_config("good_node");
        // The bad cases are above Mach 2.0; the flight stays below 1.6.
        external(&mut cfg, &td, Some(&|m, _| NodeQuality::new(Origin::Interpolated, if m >= 2.0 { Some(Convergence::Diverged) } else { CONV })));
        assert_eq!(crate::run_sim(&cfg, None).unwrap(), None);
        let j = read(&cfg, "summary.json");
        let q = &j["aero_quality"];
        assert_eq!((q["known"].as_bool(), q["nodes_converged"].as_bool(), q["within_hull"].as_bool()), (Some(true), Some(true), Some(true)));
        assert!(q["unconverged"].is_null() && q["lookups"].as_u64().unwrap() > 1000);
        assert!(!has(&j, "O550") && !has(&j, "O551") && !has(&j, "O552"), "{}", j["warnings"]);
    }

    #[test]
    fn extrapolated_and_unverified_nodes_warn_without_exit_3() {
        let (mut cfg, td) = sample_config("extrap");
        // Below Mach 0.2 the table is held at its first computed Mach number; the cases around Mach 1.0 have no verdict.
        external(
            &mut cfg,
            &td,
            Some(&|m, _| match m {
                m if m < 0.2 => NodeQuality::new(Origin::Extrapolated, CONV),
                m if (0.9..=1.1).contains(&m) => NodeQuality::new(Origin::Interpolated, Some(Convergence::Unknown)),
                _ => NodeQuality::new(Origin::Interpolated, CONV),
            }),
        );
        assert_eq!(crate::run_sim(&cfg, None).unwrap(), None, "extrapolated nodes and unknown convergence do not stop the run");
        let j = read(&cfg, "summary.json");
        assert!(has(&j, "O551") && has(&j, "O552") && !has(&j, "O550"), "{}", j["warnings"]);
        let q = &j["aero_quality"];
        assert_eq!((q["within_hull"].as_bool(), q["nodes_converged"].as_bool()), (Some(false), Some(true)));
        assert!(q["extrapolated"]["lookups"].as_u64().unwrap() > 0 && q["unverified"]["lookups"].as_u64().unwrap() > 0);
        assert!(q["extrapolated"]["mach"][1].as_f64().unwrap() < 0.25);
    }

    #[test]
    fn an_external_table_without_the_records_runs_as_before() {
        let (mut cfg, td) = sample_config("plain_external");
        external(&mut cfg, &td, None);
        assert_eq!(crate::run_sim(&cfg, None).unwrap(), None);
        let j = read(&cfg, "summary.json");
        let q = &j["aero_quality"];
        assert_eq!((q["known"].as_bool(), q["method"].as_str()), (Some(false), Some("table")));
        assert!(q["nodes_converged"].is_null() && q["within_hull"].is_null() && q["provenance"].is_null());
        for code in ["O034", "O547", "O548", "O549", "O550", "O551", "O552"] {
            assert!(!has(&j, code), "{code}: {}", j["warnings"]);
        }
    }

    #[test]
    fn a_barrowman_run_records_its_provenance_and_model_nodes() {
        let (cfg, _td) = sample_config("barrowman_prov");
        assert_eq!(crate::run_sim(&cfg, None).unwrap(), None);
        let side = read(&cfg, "aero_table.json");
        assert_eq!(side["format_version"], 5);
        assert_eq!(side["provenance"]["method"], "barrowman");
        assert_eq!(side["provenance"]["ignisyeet_version"], env!("CARGO_PKG_VERSION"));
        assert_eq!(side["provenance"]["config_hash"], side["source_hash"]);
        assert_eq!(side["quality"]["states"], serde_json::json!([{"origin": "model"}]));
        let j = read(&cfg, "summary.json");
        let q = &j["aero_quality"];
        assert_eq!((q["known"].as_bool(), q["method"].as_str(), q["nodes_converged"].as_bool()), (Some(true), Some("barrowman"), Some(true)));
        assert_eq!(q["by_origin"]["model"], q["lookups"]);
        assert_eq!(q["provenance"]["method"], "barrowman");
        for code in ["O034", "O547", "O548", "O549", "O550", "O551", "O552"] {
            assert!(!has(&j, code), "{code}: {}", j["warnings"]);
        }
        // A table cached by the previous format (no records in the sidecar) is still a model table in memory.
        let path = cfg.out_dir().join("aero_table.json");
        let mut old = side.clone();
        old.as_object_mut().unwrap().remove("quality");
        old.as_object_mut().unwrap().remove("provenance");
        old["format_version"] = 4.into();
        std::fs::write(&path, serde_json::to_string(&old).unwrap()).unwrap();
        assert_eq!(crate::run_sim(&cfg, None).unwrap(), None);
        assert_eq!(read(&cfg, "summary.json")["aero_quality"]["known"], true);
        assert!(!read(&cfg, "aero_table.json").get("quality").is_some_and(|q| !q.is_null()), "a cached table is not rewritten");
    }

    #[test]
    fn range_excursions_are_in_the_warnings_with_their_exit_codes() {
        // Mach: a table that stops at Mach 0.5 for a flight to Mach 1.5 (IY-O022, companion IY-O547).
        let (mut cfg, _td) = sample_config("range_mach");
        cfg.aero.mach_max = 0.5;
        let why = crate::run_sim(&cfg, None).unwrap().expect("beyond the Mach range");
        assert!(why.starts_with("RESULTS NOT USABLE: [IY-O022] "), "{why}");
        let j = read(&cfg, "summary.json");
        assert!(has(&j, "O547"), "{}", j["warnings"]);
        let w = j["warnings"].as_array().unwrap().iter().map(|w| w.as_str().unwrap()).find(|w| w.starts_with("[IY-O547]")).unwrap();
        assert!(w.contains("lookups beyond the aero table's Mach range") && w.ends_with("(exit status 3, IY-O022)"), "{w}");
        assert!(
            !j["warnings"].as_array().unwrap().iter().any(|w| w.as_str().unwrap().contains("RESULTS NOT USABLE")),
            "the exit prefix stays out of the warnings"
        );
        // Angle: a ballistic descent beyond a table that stops at 30 degrees (IY-O024, companion IY-O549).
        let (mut cfg, _td) = sample_config("range_angle");
        cfg.wind.speed = 4.0;
        cfg.wind.direction_deg = 90.0;
        cfg.aero.alpha_max_deg = 30.0;
        let why = crate::run_sim(&cfg, Some(sim::Descent::Ballistic)).unwrap().expect("beyond the angle range");
        assert!(why.starts_with("RESULTS NOT USABLE: [IY-O024] "), "{why}");
        assert!(has(&read(&cfg, "summary.json"), "O549"));
        // A flight inside the table has neither.
        let (cfg, _td) = sample_config("range_ok");
        assert_eq!(crate::run_sim(&cfg, None).unwrap(), None);
        let j = read(&cfg, "summary.json");
        assert!(!has(&j, "O547") && !has(&j, "O548") && !has(&j, "O549"));
    }

    #[test]
    fn dispersion_aggregates_the_quality_of_all_runs_and_exits_3() {
        let small = |cfg: &mut Config| {
            cfg.dispersion.wind_speeds = vec![2.0, 6.0];
            cfg.dispersion.directions = 2;
            cfg.dispersion.monte_carlo.samples = 6;
            cfg.recovery.enabled = false;
        };
        let bad = |m: f64, _: f64| NodeQuality::new(Origin::Interpolated, if (0.8..=1.2).contains(&m) { Some(Convergence::LimitCycle) } else { CONV });
        let good = |m: f64, _: f64| NodeQuality::new(Origin::Interpolated, if m >= 2.0 { Some(Convergence::LimitCycle) } else { CONV });
        for mode in [sim::DispersionMode::WindGrid, sim::DispersionMode::MonteCarlo] {
            let file = if mode == sim::DispersionMode::WindGrid { "dispersion_meta.json" } else { "dispersion_summary.json" };
            let (mut cfg, td) = sample_config("disp_bad");
            small(&mut cfg);
            cfg.dispersion.mode = mode;
            external(&mut cfg, &td, Some(&bad));
            let why = crate::run_dispersion(&cfg).unwrap().expect("unconverged CFD nodes were used by the runs");
            assert!(why.starts_with("RESULTS NOT USABLE: [IY-O034] ") && why.contains("limit_cycle"), "{mode:?}: {why}");
            let j = read(&cfg, file);
            assert!(has(&j, "O550"), "{mode:?}: {}", j["warnings"]);
            let q = &j["aero_quality"];
            assert_eq!(q["nodes_converged"].as_bool(), Some(false));
            assert!(q["by_status"]["limit_cycle"].as_u64().unwrap() > 0 && q["lookups"].as_u64().unwrap() > 1000);
            // The same study off the bad nodes.
            let (mut cfg, td) = sample_config("disp_good");
            small(&mut cfg);
            cfg.dispersion.mode = mode;
            external(&mut cfg, &td, Some(&good));
            let r = crate::run_dispersion(&cfg).unwrap();
            let j = read(&cfg, file);
            assert!(r.as_deref().is_none_or(|w| !w.contains("IY-O034")), "{mode:?}: {r:?}");
            assert_eq!(j["aero_quality"]["nodes_converged"].as_bool(), Some(true), "{mode:?}");
            assert!(!has(&j, "O550"));
        }
    }

    #[test]
    fn the_cfd_drag_file_adds_up_to_the_table_and_travels_with_it() {
        use cfd::forces::{AxialRow, BodyCoeffs};
        let (cfg, _td) = sample_config("cfd_drag");
        let g = crate::geometry(&cfg).unwrap();
        let model = aero::AeroModel::new(g, crate::aero_options(&cfg).unwrap());
        let (machs, alphas) = ([0.3, 0.8, 1.2, 2.0, 3.0], [0.0, 4.0, 8.0, 16.0]);
        let points: Vec<cfd::table::SolvedPoint> = machs
            .iter()
            .flat_map(|&m| alphas.iter().map(move |&a| (m, a)))
            .map(|(m, a)| {
                let cn = (2.0 + 0.3 * m) * (2.0 * f64::to_radians(a)).sin();
                cfd::table::SolvedPoint {
                    mach: m,
                    alpha_deg: a,
                    coeffs: Some(BodyCoeffs { cn, ca: 0.2 + 0.1 * m + 0.002 * a * a, mom: cn * (1.0 + 0.05 * m) }),
                }
            })
            .collect();
        for flow in [cfd::config::FlowModel::Euler, cfd::config::FlowModel::Rans] {
            let (table, fill) = cfd::table::build_from_points(&points, &model, flow, "h".into(), aero::Extrapolation::Linear).unwrap();
            let report = cfd::CfdReport { axial: fill.axial, ..Default::default() };
            crate::write_cfd_drag(&cfg, &report).unwrap();
            let text = std::fs::read_to_string(cfg.out_dir().join("aero_drag_cfd.csv")).unwrap();
            let mut lines = text.lines();
            assert_eq!(lines.next(), Some(AxialRow::CSV_HEADER));
            let rows: Vec<Vec<f64>> = lines.map(|l| l.split(',').map(|v| v.parse().unwrap()).collect()).collect();
            assert_eq!(rows.len(), table.rows(), "one row per node of the table");
            let col = |name: &str| AxialRow::CSV_HEADER.split(',').position(|c| c == name).unwrap();
            let parts = ["ca_cfd", "friction", "base", "fin_edges", "fin_te_base", "boattail", "extra", "roughness"].map(col);
            let (nozzle, floor_off, floor_on, ca_off, ca_on) = (col("nozzle_removed"), col("floor_off"), col("floor_on"), col("ca_off"), col("ca_on"));
            for r in &rows {
                let c = table.lookup(r[0], r[1].to_radians());
                let sum: f64 = parts.iter().map(|&k| r[k]).sum();
                // The parts add up to the table's drag at the node: power off, and power on without the nozzle's share of the base.
                assert!((sum + r[floor_off] - c.ca_off).abs() < 1e-9 && (r[ca_off] - c.ca_off).abs() < 1e-9, "{flow:?} M {} a {}", r[0], r[1]);
                assert!((sum - r[nozzle] + r[floor_on] - c.ca_on).abs() < 1e-9 && (r[ca_on] - c.ca_on).abs() < 1e-9, "{flow:?} M {} a {}", r[0], r[1]);
            }
        }
        // `--aero-table` copies the file with the table.
        assert!(crate::AERO_SIDE_FILES.contains(&"aero_drag_cfd.csv"));
    }
}
