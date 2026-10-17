// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Cross-check of `cfd::gci` against the research implementation of IY-TR-2026-01 (`nasa_vv/gci.py`, Celik et al. 2008) on
//! the grid triplets of the TR results, and the gates against the rows in which the TR found the GCI not to contain the
//! true error.
//!
//! `data/gci/research_crosscheck.csv` holds 46 triplets (layer 0 and 1, the existing Basic Finner and sample rocket
//! studies: constant and non-constant refinement ratios, 2-D and 3-D) with the outputs of the research code evaluated on
//! the printed inputs at the precision of a double (`data/gci/make_research_crosscheck.py` writes it), and the values the
//! result files print.

use cfd::gci::{assess_series, estimate, CaseState, FamilyGates, Gate, GateResult, GciCriteria, Iterative, Ratios, Sample, TripletResult, Verdict};
use std::collections::HashMap;
use std::path::Path;

struct Row {
    id: String,
    source: String,
    study: String,
    condition: String,
    quantity: String,
    r21: f64,
    r32: f64,
    f: [f64; 3],
    p: f64,
    extrapolated: f64,
    e_ext21: f64,
    gci_fine: f64,
    gci_coarse: f64,
    asymptotic_ratio: f64,
    printed_order: String,
    printed_extrapolated: String,
    printed_gci_fine_pct: String,
    printed_gci_coarse_pct: String,
    printed_asymptotic_ratio: String,
    true_error_pct: Option<f64>,
    gci_bounds_error: Option<bool>,
}

fn rows() -> Vec<Row> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/gci/research_crosscheck.csv");
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap().split(',').collect();
    lines
        .map(|l| {
            let v: Vec<&str> = l.split(',').collect();
            assert_eq!(v.len(), head.len(), "{l}");
            let m: HashMap<&str, &str> = head.iter().copied().zip(v.iter().copied()).collect();
            let num = |k: &str| m[k].parse::<f64>().unwrap_or_else(|_| panic!("{k} of {l}"));
            Row {
                id: m["id"].into(),
                source: m["source"].into(),
                study: m["study"].into(),
                condition: m["condition"].into(),
                quantity: m["quantity"].into(),
                r21: num("r21"),
                r32: num("r32"),
                f: [num("f1"), num("f2"), num("f3")],
                p: num("p"),
                extrapolated: num("extrapolated"),
                e_ext21: num("e_ext21"),
                gci_fine: num("gci_fine"),
                gci_coarse: num("gci_coarse"),
                asymptotic_ratio: num("asymptotic_ratio"),
                printed_order: m["printed_order"].into(),
                printed_extrapolated: m["printed_extrapolated"].into(),
                printed_gci_fine_pct: m["printed_gci_fine_pct"].into(),
                printed_gci_coarse_pct: m["printed_gci_coarse_pct"].into(),
                printed_asymptotic_ratio: m["printed_asymptotic_ratio"].into(),
                true_error_pct: m["true_error_pct"].parse().ok(),
                gci_bounds_error: match m["gci_bounds_error"] {
                    "True" => Some(true),
                    "False" => Some(false),
                    _ => None,
                },
            }
        })
        .collect()
}

fn rel(a: f64, b: f64) -> f64 {
    if a == b {
        0.0
    } else {
        (a - b).abs() / a.abs().max(b.abs())
    }
}

/// Half a unit of the last printed digit of `printed` (`0.81574278` -> 5e-9, `2.4e-05` -> 5e-7).
fn half_ulp(printed: &str) -> f64 {
    let (mant, exp) = match printed.split_once(['e', 'E']) {
        Some((m, e)) => (m, e.parse::<i32>().unwrap()),
        None => (printed, 0),
    };
    let decimals = mant.split_once('.').map_or(0, |(_, d)| d.len()) as i32;
    0.5 * 10f64.powi(exp - decimals)
}

#[test]
fn the_fixture_covers_constant_and_non_constant_ratios_of_every_result_file() {
    let r = rows();
    assert_eq!(r.len(), 46);
    for s in ["layer0_gci.csv", "gci_existing.csv", "gci_sample_euler.csv"] {
        assert!(r.iter().any(|x| x.source == s), "{s}");
    }
    let constant = r.iter().filter(|x| x.r21 == x.r32).count();
    assert!(constant >= 15 && r.len() - constant >= 15, "{constant} constant of {}", r.len());
    assert!(r.iter().filter(|x| x.source != "layer0_gci.csv").count() >= 5);
}

/// The product's estimate equals the research implementation's to 1e-9 relative: order, extrapolated value, `e_ext`, both
/// GCIs and the asymptotic-range ratio (the research column is the inverse of the one the product uses).
#[test]
fn the_estimate_reproduces_the_research_implementation_to_1e_9() {
    let mut worst = 0.0f64;
    for r in rows() {
        let e = estimate(r.f, r.r21, r.r32, 1.25).unwrap_or_else(|err| panic!("row {} ({} {} {}): {err}", r.id, r.condition, r.quantity, r.study));
        let ratio = e.gci_coarse / (e.r21.powf(e.p) * e.gci_fine);
        for (name, a, b) in [
            ("p", e.p, r.p),
            ("extrapolated", e.extrapolated, r.extrapolated),
            ("e_ext", e.e_ext, r.e_ext21),
            ("gci_fine", e.gci_fine, r.gci_fine),
            ("gci_coarse", e.gci_coarse, r.gci_coarse),
            ("asymptotic ratio (inverse of the research column)", ratio, 1.0 / r.asymptotic_ratio),
        ] {
            let d = rel(a, b);
            worst = worst.max(d);
            assert!(d < 1e-9, "row {} ({} / {} / {}): {name} {a} against the research {b} (relative {d:.2e})", r.id, r.study, r.condition, r.quantity);
        }
    }
    println!("largest relative difference to the research implementation: {worst:.2e}");
}

/// The printed values of the result files. They were computed from unrounded inputs and printed with 6 to 10 digits, while the
/// fixture takes the printed inputs: the finest difference `eps21` is about 1e-4 of the value, so the printed inputs fix the order
/// to about 1e-5 relative, and a non-constant ratio (printed with 8 digits) adds as much. The comparison is therefore at 3e-5
/// relative (or the printed precision where that is coarser); the 1e-9 comparison is the one above.
#[test]
fn the_estimate_agrees_with_the_printed_values_of_the_result_files() {
    let mut worst = [0.0f64; 5];
    for r in rows() {
        let e = estimate(r.f, r.r21, r.r32, 1.25).unwrap();
        // the printed column is r21^p GCI21 / GCI32
        let printed_ratio = 1.0 / (e.gci_coarse / (e.r21.powf(e.p) * e.gci_fine));
        let items = [
            (e.p, &r.printed_order),
            (e.extrapolated, &r.printed_extrapolated),
            (100.0 * e.gci_fine, &r.printed_gci_fine_pct),
            (100.0 * e.gci_coarse, &r.printed_gci_coarse_pct),
            (printed_ratio, &r.printed_asymptotic_ratio),
        ];
        for (k, (value, printed)) in items.into_iter().enumerate() {
            let printed_v: f64 = printed.parse().unwrap();
            let d = (value - printed_v).abs();
            worst[k] = worst[k].max(d / printed_v.abs());
            assert!(d <= (3e-5 * printed_v.abs()).max(1.0001 * half_ulp(printed)), "row {} column {k}: {value} against the printed {printed}", r.id);
        }
    }
    println!("largest relative difference to the printed values (order, extrapolated, GCI_fine, GCI_coarse, asymptotic ratio): {worst:?}");
}

fn pass(g: Gate) -> GateResult {
    GateResult { gate: g, verdict: Verdict::Pass, reason: String::new(), detail: "not applicable to this study".into(), warnings: Vec::new() }
}

/// The gates of one triplet of a row, with the gates that need mesh data (G2, G3) and the iterative uncertainty (G4: every
/// run reached its residual target, no uncertainty is recorded and 0 is used) set to pass, so that G1, G5, G6 and G7 speak.
fn assess(r: &Row) -> TripletResult {
    let samples: Vec<Sample> = r.f.iter().map(|&v| Sample { value: v, state: CaseState::Converged, iterative: Iterative::Known(0.0) }).collect();
    let ratios = Ratios { nominal: vec![r.r21, r.r32], measured: Some(vec![r.r21, r.r32]) };
    let family = [FamilyGates { g2: pass(Gate::G2), g3: pass(Gate::G3) }];
    assess_series(&samples, &ratios, &family, &GciCriteria::default()).remove(0)
}

fn verdict_line(t: &TripletResult) -> String {
    t.gates.iter().map(|g| format!("{}={}", g.gate.id(), g.verdict.name())).collect::<Vec<_>>().join(" ")
}

/// The rows of the exact-solution study (layer 0) in which the TR found the GCI not to contain the true error, against what
/// the gates of the product say about them. The outcome is recorded as it is: the gates flag the cone Cp row through the
/// order limit of 3, and none of the others.
#[test]
fn the_exact_solution_rows_where_the_gci_failed_to_bound_the_error() {
    let rows: Vec<Row> = rows().into_iter().filter(|r| r.source == "layer0_gci.csv").collect();
    assert_eq!(rows.len(), 12);
    let mut violated = Vec::new();
    let mut flagged_violated = Vec::new();
    let mut table = String::new();
    for r in &rows {
        let t = assess(r);
        let e = estimate(r.f, r.r21, r.r32, 1.25).unwrap();
        let bound_pct = 100.0 * e.gci_fine;
        let true_err = r.true_error_pct.expect("layer 0 rows carry the true error");
        let bounds = r.gci_bounds_error.expect("layer 0 rows record whether the GCI bounds the error");
        // the TR's own flag agrees with the numbers
        assert_eq!(bounds, bound_pct >= true_err * 0.999, "{} {}: bound {bound_pct} true {true_err}", r.condition, r.quantity);
        let name = format!("{} / {}", r.condition, r.quantity);
        table += &format!(
            "{name:<42} p {:6.3}  GCI {:8.4} %  true error {:8.4} %  {}  {}  {}\n",
            e.p,
            bound_pct,
            true_err,
            if bounds { "bounds    " } else { "VIOLATED  " },
            if t.computed { "computed    " } else { "not computed" },
            verdict_line(&t)
        );
        if !bounds {
            violated.push(name.clone());
            if !t.computed {
                flagged_violated.push(name);
            }
        }
    }
    println!("{table}");
    assert_eq!(violated.len(), 5, "{table}");
    assert!(violated.iter().any(|v| v.contains("cone M=2.35 / wall_cp")) && violated.iter().filter(|v| v.starts_with("plate")).count() == 3, "{table}");
    // the order limit of 3 flags the cone Cp row (p = 3.39, true error 3.2 times the GCI), the research flag of 4 did not
    let cone = rows.iter().find(|r| r.condition == "cone M=2.35" && r.quantity == "wall_cp").unwrap();
    let t = assess(cone);
    assert!(!t.computed);
    assert_eq!(t.gate(Gate::G6).verdict, Verdict::Fail);
    assert_eq!(t.gate(Gate::G6).reason, "order_out_of_range");
    assert!(t.status().starts_with("not computed: G6 order"), "{}", t.status());
    // ... and no gate flags the other four rows: the GCI is reported and does not contain the error
    assert_eq!(flagged_violated, ["cone M=2.35 / wall_cp"], "{table}");
    for (cond, q) in [("cone_sym_axis M=2.35", "wall_cp"), ("plate M=0.2", "theta_eta"), ("plate M=0.2", "delta_star_eta_ue"), ("plate M=0.2", "theta_eta_ue")]
    {
        let r = rows.iter().find(|r| r.condition == cond && r.quantity == q).unwrap();
        let t = assess(r);
        assert!(t.computed, "{cond} {q}: {}", t.status());
        assert_eq!(t.gate(Gate::G7).verdict, Verdict::NotTested, "three levels");
        assert_eq!(t.flags, ["asymptotic range not tested"]);
        assert_eq!(r.gci_bounds_error, Some(false));
    }
}

/// Where the product gates and the research screens disagree on the 46 triplets. The research code refuses a triplet that is
/// not monotone (the same G5), and its notes flag an order below 0.5 or above 4. G6 of the product refuses an order below 0.5
/// or above 3.0, so it differs on 3 < p <= 4, and it only warns between 0.5 and 1.
#[test]
fn the_gates_against_the_research_flags() {
    let mut disagree = Vec::new();
    let mut warned = Vec::new();
    for r in rows() {
        let t = assess(&r);
        let research_flag = r.p < 0.5 || r.p > 4.0;
        let product_flag = t.gate(Gate::G6).verdict == Verdict::Fail;
        assert_eq!(t.gate(Gate::G5).verdict, Verdict::Pass, "row {}: the research computed an order, so the sequence is monotone", r.id);
        assert_eq!(t.gate(Gate::G1).verdict, Verdict::Pass);
        if product_flag != research_flag {
            disagree.push(format!(
                "{} {} / {} / {} / {} (p {:.3}, ratios {:.4} {:.4})",
                r.id, r.source, r.condition, r.quantity, r.printed_order, r.p, r.r21, r.r32
            ));
        }
        if !t.warnings.iter().all(|w| w.starts_with("[IY-F541]") || w.starts_with("[IY-F540]") || w.starts_with("[IY-F543]")) {
            panic!("unexpected warning {:?}", t.warnings);
        }
        if t.warnings.iter().any(|w| w.starts_with("[IY-F541]")) {
            warned.push(r.id.clone());
        }
        // a computed row carries the larger GCI of two identical bases, i.e. the research value
        if t.computed {
            let g = t.gci_fine.unwrap();
            assert!(rel(g, r.gci_fine) < 1e-9, "row {}", r.id);
        }
    }
    println!("rows on which G6 and the research flag (p < 0.5 or p > 4) differ:\n{}", disagree.join("\n"));
    println!("rows with the warning on the order (|p - 2| > 1, p in [0.5, 1)): {}", warned.join(" "));
    // p in (3, 4]: refused by G6, not flagged by the research notes
    assert!(disagree.iter().any(|d| d.contains("wall_cp") && d.contains("3.39")), "{disagree:?}");
    assert!(disagree.iter().all(|d| d.contains("(p ")));
}
