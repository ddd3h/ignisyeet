// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Provenance and quality of the aerodynamics a run used.
//!
//! * [`stamp`] records how a table was made in its sidecar (method, version, commit, cache key) and marks the nodes of a
//!   component-model table (Barrowman, panel method) as `model`;
//! * [`json`] is the `aero_quality` object of `summary.json`, `dispersion_meta.json` and `dispersion_summary.json`: what
//!   the lookups of the flight (of all runs of a dispersion study) used, by the quality map of the table;
//! * [`findings`] turns the same statistics into the entries of the `warnings` array and into the reason for exit status 3
//!   (`IY-O034`: lookups used nodes of CFD cases that did not converge);
//! * [`base_finding`] is the entry of the `warnings` array of a run whose table takes its base drag from the CFD base force
//!   (`IY-O553`), with the label of that base drag.
//!
//! A table without a quality map (an external table, a sidecar of an older version) has unknown quality: the object says
//! so and nothing is reported or refused.

use aero::quality::{Convergence, Origin, Provenance, Q_SIGNIFICANCE};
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

/// Records the fin-to-body carry-over of a component build-up table in its provenance; "none" (the default) leaves
/// the record as it was, so the sidecar of a default table has no such field.
pub fn stamp_fin_body_carryover(table: &mut AeroTable, carry: aero::FinBodyCarryover) {
    if let (false, Some(p)) = (carry.is_none(), table.meta.provenance.as_mut()) {
        p.fin_body_carryover = serde_json::to_value(carry).ok().and_then(|v| v.as_str().map(str::to_string));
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

/// `null` for an empty class of lookups. Otherwise the lookups, their Mach and angle extent, the largest dynamic pressure
/// of the class as a fraction of that of the run (`q_fraction`, null when no dynamic pressure was given) and, for a class
/// that can cause a finding, whether it matters (`significant`: `q_fraction` reached [`Q_SIGNIFICANCE`]).
fn class(stats: &QualityStats, e: &Extent, finding: bool) -> Value {
    if e.lookups == 0 {
        return Value::Null;
    }
    let mut o = extent(e, true);
    o["q_fraction"] = stats.q_fraction(e).map_or(Value::Null, num);
    if finding {
        o["significant"] = json!(stats.is_significant(e));
    }
    o
}

/// The lookups that used nodes resting on a failed case, with the number of such nodes in the table: `null` when no node
/// of the table rests on a failed case. `nodes` are table nodes, the rest is a class of lookups as in [`class`].
fn bridged(stats: &QualityStats, table: &AeroTable) -> Value {
    let nodes = table.meta.quality.as_ref().map_or(0, aero::quality::QualityMap::bridged_count);
    if nodes == 0 {
        return Value::Null;
    }
    let mut o = match class(stats, &stats.bridged, true) {
        Value::Null => json!({ "lookups": 0 }),
        o => o,
    };
    o["nodes"] = json!(nodes);
    o["lookups_unconverged"] = json!(stats.bridged_unconverged.lookups);
    o["lookups_unverified"] = json!(stats.bridged_unverified.lookups);
    o
}

/// The largest dynamic pressure of each origin and status class as a fraction of the run's: `null` for a class without
/// lookups (or when no dynamic pressure was given).
fn q_fractions(stats: &QualityStats) -> Value {
    let frac = |q: f64, n: u64| (n > 0 && stats.all.q_max > 0.0).then(|| q / stats.all.q_max).map_or(Value::Null, num);
    let by_origin: serde_json::Map<String, Value> = Origin::ALL.iter().map(|&o| (o.name().to_string(), frac(stats.q_of_origin(o), stats.origin(o)))).collect();
    let mut by_status = serde_json::Map::new();
    by_status.insert("none".into(), frac(stats.q_by_status[0], stats.by_status[0]));
    for c in Convergence::ALL {
        by_status.insert(c.name().to_string(), frac(stats.q_of_status(c), stats.status(c)));
    }
    json!({ "by_origin": by_origin, "by_status": by_status })
}

/// The record of the base drag of a RANS table (`provenance.cfd.base`), when the table has one.
pub fn base_record(table: &AeroTable) -> Option<&aero::quality::BaseProvenance> {
    recorded(table).and_then(|p| p.cfd.as_ref()).and_then(|c| c.base.as_ref())
}

/// The `base` object of `aero_quality`: the source and label of the base drag of a RANS table (`None` for a table without
/// the record: a component-model or Euler table, or one written without it, whose object has no `base` key).
fn base_json(table: &AeroTable) -> Option<Value> {
    base_record(table).map(|b| json!({ "source": b.source, "label": b.label, "crosscheck_label": b.crosscheck_label }))
}

/// `o` with the `base` object of `table` when it has one.
fn with_base(mut o: Value, table: &AeroTable) -> Value {
    if let (Some(b), Some(m)) = (base_json(table), o.as_object_mut()) {
        m.insert("base".into(), b);
    }
    o
}

/// The warning of a run whose aerodynamic table takes its base drag from the CFD base force (`IY-O553`): from the record of
/// the table, else, for a table without the record, from the configuration that built it (`configured_cfd_base`: the
/// configuration builds a CFD table with `rans_base = "cfd"` and reads no external table), so that the label is never lost.
pub fn base_finding(table: &AeroTable, configured_cfd_base: bool) -> Option<String> {
    // The cause is that of the record; a table without the record is labelled from the configuration that builds it.
    let cause = match base_record(table) {
        Some(b) if b.is_cfd() => Some(b.cause.clone().unwrap_or_else(|| "the record of the table".to_string())),
        Some(_) => None,
        None => configured_cfd_base.then(|| "rans_base = \"cfd\"".to_string()),
    };
    cause.map(|cause| {
        format!(
            "[IY-O553] the base drag of the aerodynamic table is the CFD base force ({cause}), \"{}\": its grid and closure sensitivity are not \
             evaluated by the run that made the table, and the flight rests on it; the model base and the CFD base force per Mach number are in the \
             base record of cfd_report.json and of the table's provenance",
            aero::quality::BASE_LABEL_CFD
        )
    })
}

/// The `aero_quality` object. `method` is the configured `aero.method`.
///
/// * `known`: the table has a quality map. Without one (an external table, a table written without the record) only
///   `known`, `method`, the recorded `provenance` and `base` (when recorded) are given; `nodes_converged` and
///   `within_mach_range` are `null`.
/// * `base`: the source (`model`, `cfd`) and label of the base drag of a RANS table and the label of its CFD base force
///   ([`base_record`]); absent without the record (component-model and Euler tables).
/// * `by_origin`, `by_status`: the lookups by the doubtful-most node of their interpolation stencil: its origin
///   (`model`, `computed`, `interpolated`, `empirical`, `extrapolated`) and the worst convergence status of the CFD cases
///   behind the nodes (`none`: no case, a component model). Every lookup is in one class of each. These are raw counts.
/// * `q_max_pa`, `q_fraction`: the largest dynamic pressure of the run's lookups [Pa] and, per class, the largest dynamic
///   pressure of its lookups as a fraction of it.
/// * `extrapolated`, `unconverged`, `unverified`: the lookups that used nodes outside the computed Mach range, nodes of a
///   case known not to be converged, and nodes of a case of unknown convergence (and of no case known not to be
///   converged), with their Mach and angle extent, `q_fraction` and `significant`; `null` when there were none.
///   `empirical`: the lookups whose doubtful-most node was empirical (above the highest computed angle); informational.
/// * `bridged`: the nodes of the table that rest on a case that failed (it left no coefficients, the table is bridged
///   across it; `nodes`) and the lookups that used one (`lookups`, `mach`, `alpha_deg_max`, `q_fraction`, `significant`
///   as above); `null` when no node does. Such a node carries the status of the failed case, at least `unknown`, so these
///   lookups are also counted in `unconverged` or `unverified`; `bridged` says how many of them rest on a failed case and
///   not on a case that was computed and did not converge. `lookups_unconverged` and `lookups_unverified` count the
///   lookups of those two classes whose worst status comes from a node that rests on a failed case (a lookup with a worse
///   computed case in its stencil is not one of them); the messages name the failed cases only for these.
/// * `nodes_converged`: no lookup that matters used a node of a case known not to be converged (false: the run exits with
///   status 3). A lookup matters when the class reached [`Q_SIGNIFICANCE`] of the run's maximum dynamic pressure.
/// * `within_mach_range`: no lookup that matters used an extrapolated node (outside the computed Mach range).
pub fn json(stats: &QualityStats, table: &AeroTable, method: &str) -> Value {
    let hull = serde_json::to_value(table.meta.computed_hull).unwrap_or(Value::Null);
    let prov = serde_json::to_value(recorded(table)).unwrap_or(Value::Null);
    if !stats.known {
        return with_base(json!({ "known": false, "method": method, "provenance": prov, "nodes_converged": null, "within_mach_range": null }), table);
    }
    let by_origin: serde_json::Map<String, Value> = Origin::ALL.iter().map(|&o| (o.name().to_string(), json!(stats.origin(o)))).collect();
    let mut by_status = serde_json::Map::new();
    by_status.insert("none".into(), json!(stats.by_status[0]));
    for c in Convergence::ALL {
        by_status.insert(c.name().to_string(), json!(stats.status(c)));
    }
    let o = json!({
        "known": true,
        "method": method,
        "provenance": prov,
        "computed_hull": hull,
        "lookups": stats.lookups,
        "by_origin": by_origin,
        "by_status": by_status,
        "q_max_pa": num(stats.all.q_max),
        "q_significance": Q_SIGNIFICANCE,
        "q_fraction": q_fractions(stats),
        "extent": extent(&stats.all, false),
        "extrapolated": class(stats, &stats.extrapolated, true),
        "empirical": class(stats, &stats.empirical, false),
        "unconverged": class(stats, &stats.unconverged, true),
        "unverified": class(stats, &stats.unverified, true),
        "bridged": bridged(stats, table),
        "nodes_converged": !stats.is_significant(&stats.unconverged),
        "within_mach_range": !stats.is_significant(&stats.extrapolated),
    });
    with_base(o, table)
}

/// What the quality statistics of a run call for.
#[derive(Debug, Default, PartialEq)]
pub struct Findings {
    /// Entries of the `warnings` array (`IY-O550`, `IY-O551`, `IY-O552`).
    pub warnings: Vec<String>,
    /// The exit-status-3 reason (`IY-O034`): lookups used nodes of CFD cases known not to be converged.
    pub not_usable: Option<String>,
}

/// A fraction as a percentage: one decimal below 10 %, so that "5.0 %" and "4.6 %" stay apart.
pub fn percent(f: f64) -> String {
    let p = 100.0 * f;
    if p < 10.0 {
        format!("{p:.1} %")
    } else {
        format!("{p:.0} %")
    }
}

/// `Mach 0.30 to 0.45, |alpha| up to 1.1 deg; dynamic pressure up to 63 % of the maximum` of a class of lookups.
fn range_text(stats: &QualityStats, e: &Extent) -> String {
    let q = stats.q_fraction(e).map_or(String::new(), |f| format!("; dynamic pressure up to {} of the maximum", percent(f)));
    format!("Mach {:.2} to {:.2}, |alpha| up to {:.1} deg{q}", e.mach_min, e.mach_max, e.alpha_max_deg)
}

/// The warnings and the exit reason for the lookups of a run (`stats` from [`AeroTable::quality_stats`]).
///
/// A class of lookups gives a finding only where the aerodynamics matter: when its largest dynamic pressure reached
/// [`Q_SIGNIFICANCE`] of the largest of the run ([`QualityStats::is_significant`]).
pub fn findings(stats: &QualityStats, table: &AeroTable) -> Findings {
    let mut f = Findings::default();
    if !stats.known || stats.lookups == 0 {
        return f;
    }
    let total = stats.lookups;
    // The lookups of a class whose worst status comes from a node that rests on a failed case, for the message of that class.
    let failed = |e: &Extent, remedy: &str| {
        if e.lookups == 0 {
            return String::new();
        }
        format!(
            "; {} of them used nodes that rest on a case that failed ({}): it left no coefficients and the table is bridged across it from the cases around it; {remedy}",
            e.lookups,
            range_text(stats, e)
        )
    };
    if stats.is_significant(&stats.unconverged) {
        let n = stats.unconverged.lookups;
        let classes: Vec<String> =
            Convergence::ALL.iter().filter(|c| c.is_unconverged() && stats.status(**c) > 0).map(|&c| format!("{} {}", stats.status(c), c.name())).collect();
        let body = format!(
            "{n} of {total} aero lookups used table nodes that depend on CFD cases that did not converge ({}; {}): the coefficients there carry an iterative \
             error the table does not bound; rerun those cases to convergence (more iterations, a smoother mesh) or keep the flight away from them, see \
             convergence and rans_verdict in cfd_cases.csv (a RANS case is converged only when both say so) and unconverged_cases in cfd_report.json{}",
            classes.join(", "),
            range_text(stats, &stats.unconverged),
            failed(
                &stats.bridged_unconverged,
                "failed.json in the directory of the case says why it failed, and cfd_cases.csv lists it with the status failed; after the cause is fixed, \
                 `ignisyeet aero --force` solves it again (without --force an unchanged configuration reuses the table)"
            )
        );
        f.warnings.push(format!("[IY-O550] {body} (exit status 3, IY-O034)"));
        f.not_usable = Some(format!("{NOT_USABLE}: [IY-O034] {body}"));
    }
    if stats.is_significant(&stats.extrapolated) {
        let n = stats.extrapolated.lookups;
        let computed =
            table.meta.computed_hull.and_then(|h| h.mach).map_or(String::new(), |m| format!("; the CFD cases cover Mach {:.2} to {:.2}", m[0], m[1]));
        f.warnings.push(format!(
            "[IY-O551] {n} of {total} aero lookups used table nodes outside the Mach range of the CFD cases ({}{computed}): the table holds the values of the \
             nearest computed Mach number there (CFD data is never extrapolated in Mach); add cases at those Mach numbers for the flight they matter in",
            range_text(stats, &stats.extrapolated)
        ));
    }
    if stats.is_significant(&stats.unverified) {
        let n = stats.unverified.lookups;
        f.warnings.push(format!(
            "[IY-O552] {n} of {total} aero lookups used table nodes of CFD cases whose convergence is unknown ({}): a case whose stored result has no \
             convergence classification, or with too little history to judge it; delete their done.json in the CFD working directory and run \
             `ignisyeet aero --force` to solve and classify them{}",
            range_text(stats, &stats.unverified),
            failed(
                &stats.bridged_unverified,
                "a case that failed has no done.json: failed.json in its directory says why it failed, and `ignisyeet aero --force` solves it again"
            )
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
    fn the_label_of_the_base_drag_reaches_the_run_from_the_record_or_the_configuration() {
        use aero::quality::{BaseProvenance, CfdProvenance, BASE_LABEL_CFD, BASE_LABEL_MODEL};
        let mut t = table(|_| NodeQuality::new(Origin::Computed, Some(Convergence::Converged)));
        // No record (an older table): the configuration that builds it decides; the object has no base.
        assert!(base_finding(&t, false).is_none());
        let w = base_finding(&t, true).unwrap();
        assert!(
            w.starts_with("[IY-O553] the base drag of the aerodynamic table is the CFD base force (rans_base = \"cfd\")") && w.contains(BASE_LABEL_CFD),
            "{w}"
        );
        assert!(json(&t.quality_stats(), &t, "cfd").get("base").is_none());
        // A component-model table: no base key, the object as without the record.
        let mut b = table(|_| NodeQuality::new(Origin::Model, None));
        stamp(&mut b, "barrowman");
        assert!(json(&b.quality_stats(), &b, "barrowman").get("base").is_none() && base_finding(&b, false).is_none());
        // A record decides whatever the configuration says.
        let with = |source: &str, label: &str, cause: Option<&str>| {
            let base = BaseProvenance {
                source: source.into(),
                label: label.into(),
                crosscheck_label: BASE_LABEL_CFD.into(),
                cause: cause.map(str::to_string),
                per_mach: vec![],
            };
            Some(Provenance { method: "cfd".into(), cfd: Some(CfdProvenance { base: Some(base), ..Default::default() }), ..Default::default() })
        };
        t.meta.provenance = with("model", BASE_LABEL_MODEL, None);
        assert!(base_finding(&t, true).is_none());
        let j = json(&t.quality_stats(), &t, "cfd");
        assert_eq!(j["base"], serde_json::json!({"source": "model", "label": "model base (default)", "crosscheck_label": BASE_LABEL_CFD}));
        assert_eq!(j["provenance"]["cfd"]["base"]["label"], "model base (default)");
        t.meta.provenance = with("cfd", BASE_LABEL_CFD, Some(cfd::base_check::CAUSE_CONFIGURED));
        assert!(base_finding(&t, false).is_some_and(|w| w.starts_with("[IY-O553] ") && w.contains("(rans_base = \"cfd\")")));
        // The CFD base of a history without the per-marker columns, the configuration saying "model": the warning names that cause
        // and does not claim rans_base = "cfd".
        t.meta.provenance = with("cfd", BASE_LABEL_CFD, Some(cfd::base_check::CAUSE_MARKERS_MISSING));
        let w = base_finding(&t, false).unwrap();
        assert!(w.contains("per-marker CFx columns") && w.contains("IY-F505") && !w.contains("rans_base = \"cfd\""), "{w}");
        // No history with the columns: the cause names IY-F506, the warning the run gave.
        t.meta.provenance = with("cfd", BASE_LABEL_CFD, Some(cfd::base_check::CAUSE_MARKERS_ABSENT));
        let w = base_finding(&t, false).unwrap();
        assert!(w.contains("per-marker CFx columns") && w.contains("IY-F506") && !w.contains("IY-F505"), "{w}");
        let mut no_map = t.clone();
        no_map.meta.quality = None;
        assert_eq!(json(&no_map.quality_stats(), &no_map, "cfd")["base"]["source"], "cfd");
    }

    #[test]
    fn a_table_without_a_map_reports_unknown_quality_and_no_findings() {
        let mut t = table(|_| NodeQuality::new(Origin::Model, None));
        t.meta.quality = None;
        t.lookup(0.5, 0.05);
        let s = t.quality_stats();
        let j = json(&s, &t, "table");
        assert_eq!((j["known"].as_bool(), j["method"].as_str()), (Some(false), Some("table")));
        assert!(j["nodes_converged"].is_null() && j["within_mach_range"].is_null() && j.get("by_origin").is_none());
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
        assert!(w[2].starts_with("[IY-O552] 1 of 4 ") && w[2].contains("run `ignisyeet aero --force` to solve and classify them"), "{}", w[2]);
        let j = json(&s, &t, "cfd");
        assert_eq!((j["nodes_converged"].as_bool(), j["within_mach_range"].as_bool(), j["known"].as_bool()), (Some(false), Some(false), Some(true)));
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
    fn lookups_on_nodes_that_rest_on_a_failed_case_are_counted_apart_from_the_computed_cases_that_did_not_converge() {
        // Row 1 (Mach 1) rests on a case that failed and was classified diverged, row 2 (Mach 2) on a computed case that
        // stalled, row 3 (Mach 3) on a case that failed and left no usable history; row 0 is clean.
        let t = table(|i| match i {
            1 => NodeQuality::new(Origin::Interpolated, Some(Convergence::Diverged)).with_bridged(true),
            2 => NodeQuality::new(Origin::Computed, Some(Convergence::Stalled)),
            3 => NodeQuality::new(Origin::Interpolated, Some(Convergence::Unknown)).with_bridged(true),
            _ => NodeQuality::new(Origin::Interpolated, Some(Convergence::Converged)),
        });
        t.lookup_q(0.0, 0.02, 50_000.0); // row 0 only
        t.lookup_q(1.0, 0.02, 50_000.0); // row 1 only: the failed case, diverged
        t.lookup_q(2.0, 0.02, 80_000.0); // row 2 only: the computed case that stalled
        t.lookup_q(3.0, 0.02, 40_000.0); // row 3 only: the failed case without a verdict
        let s = t.quality_stats();
        assert_eq!((s.unconverged.lookups, s.unverified.lookups, s.bridged.lookups), (2, 1, 2), "{s:?}");
        assert_eq!((s.bridged_unconverged.lookups, s.bridged_unverified.lookups), (1, 1), "{s:?}");
        let j = json(&s, &t, "cfd");
        assert_eq!(j["bridged"]["nodes"], 6, "two rows of three nodes");
        assert_eq!((j["bridged"]["lookups"].as_u64(), j["bridged"]["significant"].as_bool()), (Some(2), Some(true)));
        assert_eq!((j["bridged"]["lookups_unconverged"].as_u64(), j["bridged"]["lookups_unverified"].as_u64()), (Some(1), Some(1)));
        assert_eq!(j["bridged"]["mach"], json!([1.0, 3.0]));
        assert!((j["bridged"]["q_fraction"].as_f64().unwrap() - 0.625).abs() < 1e-12);
        assert_eq!(j["unconverged"]["lookups"], 2, "the failed case is in the class of its status, like the computed one");
        let f = findings(&s, &t);
        // The exit-3 message names the lookups whose worst status comes from the failed case, not those of the unknown one.
        let why = f.not_usable.as_deref().unwrap();
        assert!(why.contains("(1 stalled, 1 diverged;") && why.contains("; 1 of them used nodes that rest on a case that failed (Mach 1.00 to 1.00"), "{why}");
        assert!(why.contains("failed.json") && why.contains("status failed"), "{why}");
        // A plain `aero` reuses the cached table: the remedy names --force.
        assert!(why.contains("after the cause is fixed, `ignisyeet aero --force` solves it again"), "{why}");
        let w = f.warnings.iter().find(|w| w.starts_with("[IY-O552]")).unwrap();
        assert!(w.contains("; 1 of them used nodes that rest on a case that failed (Mach 3.00 to 3.00") && w.contains("has no done.json"), "{w}");
        assert!(w.contains("says why it failed, and `ignisyeet aero --force` solves it again"), "{w}");
        // A table that has no such node says null, and the messages carry no clause and no remark about failed cases.
        let plain = table(|_| NodeQuality::new(Origin::Interpolated, Some(Convergence::Stalled)));
        plain.lookup(0.5, 0.02);
        let j = json(&plain.quality_stats(), &plain, "cfd");
        assert!(j["bridged"].is_null());
        let why = findings(&plain.quality_stats(), &plain).not_usable.unwrap();
        assert!(!why.contains("failed") && !why.contains("failed.json"), "{why}");
        // Nodes that rest on a failed case, and no lookup that used one: the object says so.
        let t = table(|i| NodeQuality::new(Origin::Interpolated, Some(Convergence::Unknown)).with_bridged(i == 3));
        t.lookup(0.5, 0.02);
        let j = json(&t.quality_stats(), &t, "cfd");
        assert_eq!((j["bridged"]["nodes"].as_u64(), j["bridged"]["lookups"].as_u64()), (Some(3), Some(0)));
        assert!(j["bridged"].get("mach").is_none());
    }

    #[test]
    fn the_failed_case_clause_is_only_in_the_message_of_the_class_whose_worst_status_comes_from_the_failed_case() {
        // Row 1: a computed case that stalled and, in the same stencil columns, a failed case of unknown convergence
        // (Mach 1, alpha 0 and 5 deg: the failed case at alpha 0, the stalled one at alpha 5). A lookup between them has the
        // worst status stalled, which comes from the computed case.
        let meta = TableMeta {
            ref_area: 0.01,
            ref_diameter: 0.1,
            length: 1.5,
            machs: vec![0.0, 1.0, 2.0, 3.0],
            alphas_deg: vec![0.0, 5.0, 10.0],
            ..Default::default()
        };
        let mut t = AeroTable::from_fn(meta, |_, a| AeroCoeffs { cn: a.to_radians(), cna: 1.0, xcp: 1.0, ca_on: 0.5, ca_off: 0.5, ..Default::default() });
        let node = |k: usize| {
            let (i, j) = (k / 3, k % 3);
            match (i, j) {
                (1, 0) => NodeQuality::new(Origin::Interpolated, Some(Convergence::Unknown)).with_bridged(true),
                (1, 1) => NodeQuality::new(Origin::Computed, Some(Convergence::Stalled)),
                _ => NodeQuality::new(Origin::Interpolated, Some(Convergence::Converged)),
            }
        };
        t.set_quality(QualityMap::from_nodes((0..12).map(node)));
        t.lookup_q(1.0, 0.05, 1000.0); // between the failed case and the stalled one
        let s = t.quality_stats();
        assert_eq!((s.bridged.lookups, s.unconverged.lookups, s.bridged_unconverged.lookups, s.bridged_unverified.lookups), (1, 1, 0, 0), "{s:?}");
        let why = findings(&s, &t).not_usable.unwrap();
        assert!(!why.contains("rest on a case that failed") && !why.contains("failed.json"), "the stalled case is a computed one: {why}");
        // The failed case alone is in the class of unknown convergence.
        t.reset_out_of_range_stats();
        t.lookup_q(1.0, 0.0, 1000.0);
        let s = t.quality_stats();
        assert_eq!((s.bridged_unverified.lookups, s.bridged_unconverged.lookups), (1, 0));
        let f = findings(&s, &t);
        assert!(f.not_usable.is_none());
        assert!(f.warnings[0].starts_with("[IY-O552]") && f.warnings[0].contains("; 1 of them used nodes that rest on a case that failed"), "{:?}", f.warnings);
    }

    #[test]
    fn a_class_of_lookups_counts_only_where_the_dynamic_pressure_matters() {
        // Row 0 (Mach 0) is extrapolated, row 1 (Mach 1) not converged, rows 2 and 3 are clean.
        let t = table(|i| match i {
            0 => NodeQuality::new(Origin::Extrapolated, Some(Convergence::Converged)),
            1 => NodeQuality::new(Origin::Interpolated, Some(Convergence::Stalled)),
            _ => NodeQuality::new(Origin::Interpolated, Some(Convergence::Converged)),
        });
        // The flight reaches 100 kPa at Mach 2.5; it used the extrapolated row at 3 kPa (Mach 0) and, between the extrapolated
        // and the stalled row, at 2 kPa (Mach 0.9).
        t.lookup_q(0.0, 0.02, 3000.0);
        t.lookup_q(0.9, 0.02, 2000.0);
        t.lookup_q(2.5, 0.02, 100_000.0);
        let s = t.quality_stats();
        assert_eq!((s.extrapolated.lookups, s.unconverged.lookups), (2, 1), "the lookup at Mach 0.9 used both rows");
        assert_eq!(s.all.q_max, 100_000.0);
        assert_eq!((s.extrapolated.q_max, s.unconverged.q_max), (3000.0, 2000.0));
        assert!((s.q_fraction(&s.extrapolated).unwrap() - 0.03).abs() < 1e-12);
        assert!(!s.is_significant(&s.extrapolated) && !s.is_significant(&s.unconverged), "3 % and 2 % of the maximum are below the line");
        assert_eq!(findings(&s, &t), Findings::default(), "no finding, no exit status 3");
        let j = json(&s, &t, "cfd");
        // The raw counts stay, the verdicts follow the significance.
        assert_eq!((j["by_origin"]["extrapolated"].as_u64(), j["by_status"]["stalled"].as_u64()), (Some(2), Some(1)));
        assert_eq!((j["nodes_converged"].as_bool(), j["within_mach_range"].as_bool()), (Some(true), Some(true)));
        assert_eq!((j["extrapolated"]["significant"].as_bool(), j["unconverged"]["significant"].as_bool()), (Some(false), Some(false)));
        assert!((j["extrapolated"]["q_fraction"].as_f64().unwrap() - 0.03).abs() < 1e-12);
        assert_eq!(j["q_max_pa"].as_f64(), Some(100_000.0));
        assert_eq!(j["q_significance"].as_f64(), Some(Q_SIGNIFICANCE));
        assert!((j["q_fraction"]["by_origin"]["extrapolated"].as_f64().unwrap() - 0.03).abs() < 1e-12);
        assert!(j["q_fraction"]["by_status"]["unfinished"].is_null(), "a class without lookups has no fraction");
        // The same lookups at 6 % and 5 % of the maximum: both count.
        t.reset_out_of_range_stats();
        t.lookup_q(0.0, 0.02, 6000.0);
        t.lookup_q(0.9, 0.02, 5000.0);
        t.lookup_q(2.5, 0.02, 100_000.0);
        let s = t.quality_stats();
        assert!(s.is_significant(&s.extrapolated) && s.is_significant(&s.unconverged));
        let f = findings(&s, &t);
        assert!(f.not_usable.as_deref().unwrap().contains("dynamic pressure up to 5.0 % of the maximum"), "{:?}", f.not_usable);
        assert!(f.warnings.iter().any(|w| w.starts_with("[IY-O551]") && w.contains("dynamic pressure up to 6.0 % of the maximum")), "{:?}", f.warnings);
        let j = json(&s, &t, "cfd");
        assert_eq!((j["nodes_converged"].as_bool(), j["within_mach_range"].as_bool()), (Some(false), Some(false)));
        // Lookups without a dynamic pressure all count (nothing says they do not matter).
        t.reset_out_of_range_stats();
        t.lookup(0.0, 0.02);
        let s = t.quality_stats();
        assert!(s.is_significant(&s.extrapolated) && s.q_fraction(&s.extrapolated).is_none());
    }

    #[test]
    fn converged_lookups_have_no_findings_and_a_clean_object() {
        let t = table(|_| NodeQuality::new(Origin::Interpolated, Some(Convergence::Converged)));
        t.lookup(0.5, 0.05);
        let s = t.quality_stats();
        assert_eq!(findings(&s, &t), Findings::default());
        let j = json(&s, &t, "cfd");
        assert_eq!((j["nodes_converged"].as_bool(), j["within_mach_range"].as_bool()), (Some(true), Some(true)));
        assert!(j["unconverged"].is_null() && j["extrapolated"].is_null() && j["unverified"].is_null() && j["empirical"].is_null());
        // No lookups: nothing to report.
        t.reset_out_of_range_stats();
        assert_eq!(findings(&t.quality_stats(), &t), Findings::default());
    }

    /// The quality map of a CFD table as the CFD stage makes it, from the cases as the runner leaves them: Mach 0.5, 1.0, 2.0 x
    /// alpha 0, 4, 8, 12, every history classified `converged`. RANS (`rans`): the case at Mach 2.0 and 4 deg accepted with a
    /// stalled residual (`status = unconverged`, `rans_verdict = stalled` in `cfd_cases.csv`). Euler: that case stopped
    /// practically converged (`status = accepted`, no verdict). `pure_class`: the status of a case is its classification alone.
    fn table_with_a_kept_case(rans: bool, pure_class: bool) -> AeroTable {
        use cfd::convergence::{Classification, Status};
        use cfd::quality::{axial_parts, axisym_columns, axisym_map, axisym_status, raw_cases};
        use cfd::table::SolvedPoint;
        let g = geom::extract(&geom::sample::SampleRocket::default().mesh(), &geom::ExtractOptions::default()).unwrap();
        let model =
            aero::AeroModel::new(g, aero::AeroOptions { mach_max: 2.5, mach_step: 0.25, alpha_max_deg: 24.0, alpha_step_deg: 2.0, ..Default::default() });
        let mut outcomes = Vec::new();
        for m in [0.5, 1.0, 2.0] {
            for a in [0.0_f64, 4.0, 8.0, 12.0] {
                let cn = (2.0 + 0.3 * m) * (2.0 * a.to_radians()).sin();
                let kept = (m, a) == (2.0, 4.0);
                let stalled = kept && rans;
                let mut r: cfd::case::CaseResult = serde_json::from_value(json!({
                    "input_hash": "h", "mach": m, "alpha_deg": a, "coeffs": {"cn": cn, "ca": 0.2 + 0.1 * m + 0.002 * a * a, "mom": cn * (1.0 + 0.05 * m)},
                    "iterations": 4000, "converged": !kept, "limit_cycle": stalled, "stalled": stalled, "residual_first": -1.0,
                    "residual_last": -3.0, "wall_seconds": 1.0
                }))
                .unwrap();
                r.convergence = Classification { status: Status::Converged, ..Default::default() };
                r.reference_peak = rans.then_some(cfd::case::ResidualPeak { rho: -1.0, nu: -4.0 });
                outcomes.push(cfd::runner::CaseOutcome {
                    spec: cfd::case::CaseSpec::new(m, a),
                    result: Some(r),
                    error: None,
                    cached: false,
                    warm: false,
                    assessment: Classification::default(),
                });
            }
        }
        let points: Vec<SolvedPoint> =
            outcomes.iter().map(|o| SolvedPoint { mach: o.spec.mach, alpha_deg: o.spec.alpha_deg, coeffs: o.result.as_ref().map(|r| r.coeffs) }).collect();
        // RANS with the model base, Euler with the base from the CFD axial force (as the CFD stage builds them).
        let flow = if rans { cfd::config::FlowModel::Rans } else { cfd::config::FlowModel::Euler };
        let build = |p: &[SolvedPoint]| cfd::table::build_from_points_roll(p, &model, flow, String::new(), aero::Extrapolation::Linear, &[], !rans, false);
        let (mut tab, fill) = build(&points).unwrap();
        let mut cases = raw_cases(&outcomes);
        if pure_class {
            for (c, o) in cases.iter_mut().zip(&outcomes) {
                c.status = cfd::quality::convergence_of(o.convergence().status);
            }
        }
        let parts = |mach: f64, alpha_rad: f64| axial_parts(flow, false, !rans, &model, mach, alpha_rad);
        let status = axisym_status(&tab, &points, &cases, cfd::config::AlphaMode::Single, &parts, &|p: &[SolvedPoint]| build(p).ok().map(|r| r.0));
        let usable: Vec<f64> = fill.slopes.iter().map(|s| s.0).collect();
        let (q, hull) = axisym_map(&tab.meta.machs, &tab.meta.alphas_deg, &axisym_columns(&points, &usable), &status);
        tab.set_quality(q);
        tab.meta.computed_hull = Some(hull);
        tab.meta.provenance = Some(Provenance {
            method: "cfd".into(),
            cfd: Some(aero::quality::CfdProvenance { cases: cfd::quality::run_case_counts(&outcomes), ..Default::default() }),
            ..Default::default()
        });
        tab
    }

    #[test]
    fn nodes_of_a_case_accepted_with_a_stalled_residual_are_unconverged_although_its_history_is_classified_converged() {
        let t = table_with_a_kept_case(true, false);
        let node = |m: f64, a: f64| {
            let i = t.meta.machs.iter().position(|&x| (x - m).abs() < 1e-9).unwrap();
            let j = t.meta.alphas_deg.iter().position(|&x| (x - a).abs() < 1e-9).unwrap();
            t.meta.quality.as_ref().unwrap().node(i * t.meta.alphas_deg.len() + j).unwrap()
        };
        // The node of the stalled case and the nodes that depend on it carry `stalled`; a column of its own stays converged.
        assert_eq!(node(2.0, 4.0), NodeQuality::new(Origin::Computed, Some(Convergence::Stalled)));
        assert_eq!(node(2.0, 0.0).convergence, Some(Convergence::Stalled), "the zero-angle slope of the column rests on the 4 deg case");
        assert_eq!(node(0.5, 4.0), NodeQuality::new(Origin::Computed, Some(Convergence::Converged)));
        // The counts of the record: 11 converged, 1 stalled, as cfd_cases.csv says (status).
        let cases = &recorded(&t).unwrap().cfd.as_ref().unwrap().cases;
        assert_eq!((cases.total, cases.converged, cases.stalled, cases.unconverged()), (12, 11, 1, 1));
        // A flight through the stalled case: the lookups count as unconverged, the run warns IY-O550 and exits 3 with IY-O034; one
        // that stays on the converged column does not.
        t.lookup(2.0, 4f64.to_radians());
        t.lookup(0.5, 4f64.to_radians());
        let s = t.quality_stats();
        assert_eq!((s.lookups, s.unconverged.lookups, s.status(Convergence::Stalled)), (2, 1, 1));
        let f = findings(&s, &t);
        assert!(
            f.not_usable.as_deref().is_some_and(|w| w.starts_with("RESULTS NOT USABLE: [IY-O034] 1 of 2 aero lookups") && w.contains("1 stalled")),
            "{f:?}"
        );
        assert!(f.warnings[0].starts_with("[IY-O550] 1 of 2 ") && f.warnings[0].contains("see convergence and rans_verdict in cfd_cases.csv"), "{f:?}");
        assert_eq!(json(&s, &t, "cfd")["nodes_converged"].as_bool(), Some(false));
        // With the classification alone the same flight would pass as converged: the case the cases table lists as unconverged.
        let old = table_with_a_kept_case(true, true);
        old.lookup(2.0, 4f64.to_radians());
        old.lookup(0.5, 4f64.to_radians());
        assert_eq!(findings(&old.quality_stats(), &old), Findings::default());
    }

    #[test]
    fn nodes_of_an_euler_case_kept_as_practically_converged_with_a_history_classified_converged_are_converged() {
        // The Euler case at Mach 2.0 and 4 deg stopped short of the residual target (status = accepted, no RANS verdict); its
        // history is classified converged, and so are its nodes: the counts, the lookups and the run say converged.
        let t = table_with_a_kept_case(false, false);
        let i = t.meta.machs.iter().position(|&x| (x - 2.0).abs() < 1e-9).unwrap();
        let j = t.meta.alphas_deg.iter().position(|&x| (x - 4.0).abs() < 1e-9).unwrap();
        assert_eq!(
            t.meta.quality.as_ref().unwrap().node(i * t.meta.alphas_deg.len() + j),
            Some(NodeQuality::new(Origin::Computed, Some(Convergence::Converged)))
        );
        let cases = &recorded(&t).unwrap().cfd.as_ref().unwrap().cases;
        assert_eq!((cases.total, cases.converged, cases.unconverged()), (12, 12, 0));
        t.lookup(2.0, 4f64.to_radians());
        t.lookup(0.5, 4f64.to_radians());
        let s = t.quality_stats();
        assert_eq!((s.lookups, s.unconverged.lookups), (2, 0));
        assert_eq!(findings(&s, &t), Findings::default(), "no IY-O550, no IY-O034");
        assert_eq!(json(&s, &t, "cfd")["nodes_converged"].as_bool(), Some(true));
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
    fn sim_on_nodes_that_rest_on_a_failed_case_classified_diverged_exits_3_and_names_the_failed_case() {
        let (mut cfg, td) = sample_config("failed_diverged");
        // The cases between Mach 0.8 and 1.2 failed and were classified diverged; the table is bridged across them.
        external(
            &mut cfg,
            &td,
            Some(&|m, _| {
                NodeQuality::new(Origin::Interpolated, if (0.8..=1.2).contains(&m) { Some(Convergence::Diverged) } else { CONV })
                    .with_bridged((0.8..=1.2).contains(&m))
            }),
        );
        let why = crate::run_sim(&cfg, None).unwrap().expect("nodes bridged across a diverged case were used");
        assert!(why.starts_with("RESULTS NOT USABLE: [IY-O034] "), "{why}");
        assert!(why.contains("diverged") && why.contains("rest on a case that failed"), "{why}");
        let j = read(&cfg, "summary.json");
        assert!(has(&j, "O550"), "{}", j["warnings"]);
        let q = &j["aero_quality"];
        assert_eq!((q["nodes_converged"].as_bool(), q["by_status"]["diverged"].as_u64().unwrap() > 0), (Some(false), true));
        assert!(q["bridged"]["nodes"].as_u64().unwrap() > 0 && q["bridged"]["lookups"].as_u64().unwrap() > 0, "{q}");
        assert_eq!(q["bridged"]["significant"].as_bool(), Some(true));
        assert!(
            q["bridged"]["lookups"].as_u64() <= q["unconverged"]["lookups"].as_u64(),
            "the lookups that used a failed case's nodes are in the class of its status"
        );
        // Nothing about the flight changed: the same table without the map flies identically.
        let flown = j["apogee"].as_f64().unwrap();
        let (mut plain, td2) = sample_config("failed_diverged_plain");
        external(&mut plain, &td2, None);
        assert_eq!(crate::run_sim(&plain, None).unwrap(), None);
        assert_eq!(read(&plain, "summary.json")["apogee"].as_f64().unwrap(), flown);
    }

    #[test]
    fn sim_on_nodes_that_rest_on_a_failed_case_with_no_usable_history_warns_without_exit_3() {
        let (mut cfg, td) = sample_config("failed_unknown");
        external(
            &mut cfg,
            &td,
            Some(&|m, _| {
                NodeQuality::new(Origin::Interpolated, if (0.8..=1.2).contains(&m) { Some(Convergence::Unknown) } else { CONV })
                    .with_bridged((0.8..=1.2).contains(&m))
            }),
        );
        assert_eq!(crate::run_sim(&cfg, None).unwrap(), None, "unknown convergence does not stop the run");
        let j = read(&cfg, "summary.json");
        assert!(has(&j, "O552") && !has(&j, "O550"), "{}", j["warnings"]);
        let w = j["warnings"].as_array().unwrap().iter().map(|w| w.as_str().unwrap()).find(|w| w.starts_with("[IY-O552]")).unwrap();
        assert!(w.contains("rest on a case that failed") && w.contains("failed.json"), "{w}");
        let q = &j["aero_quality"];
        assert_eq!((q["nodes_converged"].as_bool(), q["bridged"]["significant"].as_bool()), (Some(true), Some(true)));
        assert!(q["bridged"]["lookups"].as_u64().unwrap() > 0 && q["unverified"]["lookups"].as_u64().unwrap() >= q["bridged"]["lookups"].as_u64().unwrap());
    }

    #[test]
    fn sim_off_the_bad_node_exits_0() {
        let (mut cfg, td) = sample_config("good_node");
        // The bad cases are above Mach 2.0; the flight stays below 1.6.
        external(&mut cfg, &td, Some(&|m, _| NodeQuality::new(Origin::Interpolated, if m >= 2.0 { Some(Convergence::Diverged) } else { CONV })));
        assert_eq!(crate::run_sim(&cfg, None).unwrap(), None);
        let j = read(&cfg, "summary.json");
        let q = &j["aero_quality"];
        assert_eq!((q["known"].as_bool(), q["nodes_converged"].as_bool(), q["within_mach_range"].as_bool()), (Some(true), Some(true), Some(true)));
        assert!(q["unconverged"].is_null() && q["lookups"].as_u64().unwrap() > 1000);
        assert!(!has(&j, "O550") && !has(&j, "O551") && !has(&j, "O552"), "{}", j["warnings"]);
    }

    #[test]
    fn extrapolated_and_unverified_nodes_where_the_aerodynamics_matter_warn_without_exit_3() {
        let (mut cfg, td) = sample_config("extrap");
        // The table is held at its Mach 1.2 values from 1.2 to 1.4 (the flight reaches Mach 1.54 at its largest dynamic
        // pressure); the cases around Mach 0.7 to 0.9 have no verdict.
        external(
            &mut cfg,
            &td,
            Some(&|m, _| match m {
                m if (1.2..=1.4).contains(&m) => NodeQuality::new(Origin::Extrapolated, CONV),
                m if (0.7..=0.9).contains(&m) => NodeQuality::new(Origin::Interpolated, Some(Convergence::Unknown)),
                _ => NodeQuality::new(Origin::Interpolated, CONV),
            }),
        );
        assert_eq!(crate::run_sim(&cfg, None).unwrap(), None, "extrapolated nodes and unknown convergence do not stop the run");
        let j = read(&cfg, "summary.json");
        assert!(has(&j, "O551") && has(&j, "O552") && !has(&j, "O550"), "{}", j["warnings"]);
        let q = &j["aero_quality"];
        assert_eq!((q["within_mach_range"].as_bool(), q["nodes_converged"].as_bool()), (Some(false), Some(true)));
        assert!(q["extrapolated"]["lookups"].as_u64().unwrap() > 0 && q["unverified"]["lookups"].as_u64().unwrap() > 0);
        assert_eq!((q["extrapolated"]["significant"].as_bool(), q["unverified"]["significant"].as_bool()), (Some(true), Some(true)));
        assert!(q["extrapolated"]["q_fraction"].as_f64().unwrap() > 0.5, "the flight reaches its largest dynamic pressure there: {q}");
        assert!(q["extrapolated"]["mach"][0].as_f64().unwrap() >= 1.1 && q["extrapolated"]["mach"][1].as_f64().unwrap() < 1.5);
    }

    #[test]
    fn nodes_used_only_at_a_small_dynamic_pressure_neither_warn_nor_stop_the_run() {
        // The default CFD Mach list starts at 0.3: the flight leaves the rail inside the held region. At sea level
        // Mach 0.3 is 4 % of the maximum dynamic pressure of the sample flight, so the held values hardly matter.
        let (mut cfg, td) = sample_config("low_q");
        external(&mut cfg, &td, Some(&|m, _| NodeQuality::new(if m < 0.3 { Origin::Extrapolated } else { Origin::Interpolated }, CONV)));
        assert_eq!(crate::run_sim(&cfg, None).unwrap(), None);
        let j = read(&cfg, "summary.json");
        let q = &j["aero_quality"];
        assert!(q["extrapolated"]["lookups"].as_u64().unwrap() > 10_000, "the launch from rest is in the held region: {q}");
        let f = q["extrapolated"]["q_fraction"].as_f64().unwrap();
        assert!(f > 0.01 && f < 0.05, "q at the edge of the held region is a few percent of the maximum: {f}");
        assert_eq!((q["extrapolated"]["significant"].as_bool(), q["within_mach_range"].as_bool()), (Some(false), Some(true)));
        assert!(!has(&j, "O551"), "{}", j["warnings"]);
        // Cases that did not converge only in that region do not stop the run either, and say so in the object.
        let (mut cfg, td) = sample_config("low_q_bad");
        external(&mut cfg, &td, Some(&|m, _| NodeQuality::new(Origin::Interpolated, if m < 0.2 { Some(Convergence::Stalled) } else { CONV })));
        assert_eq!(crate::run_sim(&cfg, None).unwrap(), None, "a stalled case where the dynamic pressure is 2 % of the maximum is not counted");
        let j = read(&cfg, "summary.json");
        let q = &j["aero_quality"];
        assert!(q["unconverged"]["lookups"].as_u64().unwrap() > 0 && q["unconverged"]["significant"].as_bool() == Some(false));
        assert_eq!(q["nodes_converged"].as_bool(), Some(true));
        assert!(!has(&j, "O550"), "{}", j["warnings"]);
        assert!(q["by_status"]["stalled"].as_u64().unwrap() > 0, "the raw counts stay");
    }

    #[test]
    fn an_external_table_without_the_records_runs_as_before() {
        let (mut cfg, td) = sample_config("plain_external");
        external(&mut cfg, &td, None);
        assert_eq!(crate::run_sim(&cfg, None).unwrap(), None);
        let j = read(&cfg, "summary.json");
        let q = &j["aero_quality"];
        assert_eq!((q["known"].as_bool(), q["method"].as_str()), (Some(false), Some("table")));
        assert!(q["nodes_converged"].is_null() && q["within_mach_range"].is_null() && q["provenance"].is_null());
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
        assert!(side["provenance"].get("cfd").is_none(), "a table that is not from CFD has no cfd record: {}", side["provenance"]);
        assert_eq!(side["quality"]["states"], serde_json::json!([{"origin": "model"}]));
        let j = read(&cfg, "summary.json");
        let q = &j["aero_quality"];
        assert_eq!((q["known"].as_bool(), q["method"].as_str(), q["nodes_converged"].as_bool()), (Some(true), Some("barrowman"), Some(true)));
        assert_eq!(q["by_origin"]["model"], q["lookups"]);
        assert_eq!(q["provenance"]["method"], "barrowman");
        for code in ["O034", "O547", "O548", "O549", "O550", "O551", "O552"] {
            assert!(!has(&j, code), "{code}: {}", j["warnings"]);
        }
        // A cached table whose sidecar has no records has unknown quality, in the results as in the sidecar (it is not
        // rewritten): the report says "not recorded" for the same table.
        let path = cfg.out_dir().join("aero_table.json");
        let mut old = side.clone();
        old.as_object_mut().unwrap().remove("quality");
        old.as_object_mut().unwrap().remove("provenance");
        old["format_version"] = 4.into();
        std::fs::write(&path, serde_json::to_string(&old).unwrap()).unwrap();
        assert_eq!(crate::run_sim(&cfg, None).unwrap(), None);
        let q = &read(&cfg, "summary.json")["aero_quality"];
        assert_eq!((q["known"].as_bool(), q["provenance"].is_null()), (Some(false), true));
        let side = read(&cfg, "aero_table.json");
        assert!(side.get("quality").is_none() && side.get("provenance").is_none() && side["format_version"] == 4, "a cached table is not rewritten");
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
    fn dispersion_on_nodes_that_rest_on_a_failed_case_exits_3_like_the_flight() {
        let (mut cfg, td) = sample_config("disp_failed");
        cfg.dispersion.wind_speeds = vec![2.0, 6.0];
        cfg.dispersion.directions = 2;
        cfg.recovery.enabled = false;
        cfg.dispersion.mode = sim::DispersionMode::WindGrid;
        external(
            &mut cfg,
            &td,
            Some(&|m, _| {
                NodeQuality::new(Origin::Interpolated, if (0.8..=1.2).contains(&m) { Some(Convergence::Diverged) } else { CONV })
                    .with_bridged((0.8..=1.2).contains(&m))
            }),
        );
        let why = crate::run_dispersion(&cfg).unwrap().expect("the runs used nodes bridged across a diverged case");
        assert!(why.starts_with("RESULTS NOT USABLE: [IY-O034] ") && why.contains("rest on a case that failed"), "{why}");
        let q = &read(&cfg, "dispersion_meta.json")["aero_quality"];
        assert_eq!((q["nodes_converged"].as_bool(), q["bridged"]["significant"].as_bool()), (Some(false), Some(true)));
        assert!(q["bridged"]["lookups"].as_u64().unwrap() > 1000, "{q}");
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
