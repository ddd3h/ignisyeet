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
    fs_roy: f64,
    p_roy: f64,
    gci_roy: f64,
    printed_order: String,
    printed_extrapolated: String,
    printed_gci_fine_pct: String,
    printed_gci_coarse_pct: String,
    printed_asymptotic_ratio: String,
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
                fs_roy: num("fs_roy"),
                p_roy: num("p_roy"),
                gci_roy: num("gci_roy"),
                printed_order: m["printed_order"].into(),
                printed_extrapolated: m["printed_extrapolated"].into(),
                printed_gci_fine_pct: m["printed_gci_fine_pct"].into(),
                printed_gci_coarse_pct: m["printed_gci_coarse_pct"].into(),
                printed_asymptotic_ratio: m["printed_asymptotic_ratio"].into(),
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
        let e = estimate(r.f, r.r21, r.r32, &GciCriteria::default())
            .unwrap_or_else(|err| panic!("row {} ({} {} {}): {err}", r.id, r.condition, r.quantity, r.study));
        let ratio = e.gci_coarse / (e.r21.powf(e.p) * e.gci_fine);
        for (name, a, b) in [
            ("p", e.p, r.p),
            ("extrapolated", e.extrapolated, r.extrapolated),
            ("e_ext", e.e_ext, r.e_ext21),
            ("gci_fine", e.gci_fine, r.gci_fine),
            ("gci_coarse", e.gci_coarse, r.gci_coarse),
            ("asymptotic ratio (inverse of the research column)", ratio, 1.0 / r.asymptotic_ratio),
            // the conservative rule (Oberkampf and Roy), written independently in the generator
            ("conservative Fs", e.conservative.fs, r.fs_roy),
            ("conservative order", e.conservative.p, r.p_roy),
            ("conservative GCI", e.conservative.gci_fine, r.gci_roy),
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
        let e = estimate(r.f, r.r21, r.r32, &GciCriteria::default()).unwrap();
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

/// One triplet with an exact solution (`data/gci/exact_solution_rows.csv`, written by `make_exact_solution_rows.py`).
struct Exact {
    id: String,
    group: String,
    condition: String,
    quantity: String,
    basis: String,
    r21: f64,
    r32: f64,
    f: [f64; 3],
    exact: f64,
}

fn exact_rows() -> Vec<Exact> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/gci/exact_solution_rows.csv");
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap().split(',').collect();
    lines
        .map(|l| {
            let v: Vec<&str> = l.split(',').collect();
            assert_eq!(v.len(), head.len(), "{l}");
            let m: HashMap<&str, &str> = head.iter().copied().zip(v.iter().copied()).collect();
            let num = |k: &str| m[k].parse::<f64>().unwrap_or_else(|_| panic!("{k} of {l}"));
            Exact {
                id: m["id"].into(),
                group: m["group"].into(),
                condition: m["condition"].into(),
                quantity: m["quantity"].into(),
                basis: m["basis"].into(),
                r21: num("r21"),
                r32: num("r32"),
                f: [num("f1"), num("f2"), num("f3")],
                exact: num("exact"),
            }
        })
        .collect()
}

/// The quantities of the exact-solution rows: the rows of one quantity are its bases (the layer-1 and d'Alembert families have a
/// nodes basis, the measured ratio, and a wall-size basis, the nominal ratio; the structured layer-0 grids have one).
fn exact_quantities() -> Vec<Vec<Exact>> {
    let mut out: Vec<Vec<Exact>> = Vec::new();
    for r in exact_rows() {
        match out.iter_mut().find(|q| q[0].group == r.group && q[0].condition == r.condition && q[0].quantity == r.quantity) {
            Some(q) => q.push(r),
            None => out.push(vec![r]),
        }
    }
    out
}

/// What the two rules give for one quantity (the larger over its bases that have an estimate), and the actual error of the
/// finest level, all as a fraction of |f1|.
struct Coverage {
    /// Observed order of the bases.
    p: Vec<f64>,
    celik: f64,
    roy: f64,
    err: f64,
}

fn coverage(q: &[Exact]) -> Option<Coverage> {
    let est: Vec<_> = q.iter().filter_map(|r| estimate(r.f, r.r21, r.r32, &GciCriteria::default()).ok()).collect();
    if est.is_empty() {
        return None;
    }
    let max = |g: fn(&cfd::gci::Estimate) -> f64| est.iter().map(g).fold(0.0, f64::max);
    Some(Coverage {
        p: est.iter().map(|e| e.p).collect(),
        celik: max(|e| e.gci_fine),
        roy: max(|e| e.conservative.gci_fine),
        err: (q[0].f[0] - q[0].exact).abs() / q[0].f[0].abs(),
    })
}

/// The product's assessment of a quantity: the gates of the levels are set to pass (an exact-solution study is one problem
/// with similar grids by construction, and its runs reached their residual target), so G1, G5, G6 and G7 speak.
fn exact_assessment(q: &[Exact]) -> TripletResult {
    let r = &q[0];
    let samples: Vec<Sample> = r.f.iter().map(|&v| Sample { value: v, state: CaseState::Converged, iterative: Iterative::Known(0.0) }).collect();
    let nodes = q.iter().find(|x| x.basis.starts_with("nodes")).unwrap_or(r);
    let size = q.iter().find(|x| x.basis.starts_with("wall_size")).unwrap_or(r);
    let ratios = Ratios { nominal: vec![size.r21, size.r32], measured: Some(vec![nodes.r21, nodes.r32]) };
    let family = [FamilyGates { g2: pass(Gate::G2), g3: pass(Gate::G3) }];
    assess_series(&samples, &ratios, &family, &GciCriteria::default()).remove(0)
}

/// The estimator against the exact solutions: for every exact-solution quantity of the research results (layer 0: the Euler
/// wedge, cone and expansion and the laminar plate on three structured grids; layer 1: the cone-cylinder through the product;
/// d'Alembert: the axial force at M 0.3), whether the GCI of each rule is at least the actual error of the finest level, and
/// what the gates of the product do with the triplet. The outcome is recorded as it is.
#[test]
fn the_estimator_against_the_exact_solutions_with_both_rules() {
    let quantities = exact_quantities();
    assert_eq!(quantities.len(), 17);
    let mut table = String::from("id   group      quantity                         p(bases)         Celik %   rule %  error %   Celik  rule   product\n");
    let (mut with_estimate, mut celik_ok, mut roy_ok) = (0, Vec::new(), 0);
    let (mut reported, mut reported_roy) = (Vec::new(), 0);
    let (mut celik_shown, mut celik_shown_covers, mut celik_withheld) = (Vec::new(), 0, Vec::new());
    let mut celik_misses = Vec::new();
    for q in &quantities {
        let t = exact_assessment(q);
        let name = format!("{} {}", q[0].condition, q[0].quantity);
        let Some(c) = coverage(q) else {
            table += &format!(
                "{:<4} {:<10} {:<32} no estimate (the sequence does not converge)  error {:.4} %   {}\n",
                q[0].id,
                q[0].group,
                name,
                100.0 * (q[0].f[0] - q[0].exact).abs() / q[0].f[0].abs(),
                t.status()
            );
            continue;
        };
        with_estimate += 1;
        let (celik_covers, roy_covers) = (c.celik >= c.err, c.roy >= c.err);
        if celik_covers {
            celik_ok.push(q[0].id.clone());
        } else {
            celik_misses.push(name.clone());
        }
        roy_ok += roy_covers as usize;
        if t.computed {
            reported.push(name.clone());
            reported_roy += roy_covers as usize;
            // the GCI of Celik et al. is beside it only where the observed order is in 0.5 to 3
            if t.gci_celik.is_some() {
                celik_shown.push(name.clone());
                celik_shown_covers += celik_covers as usize;
            } else {
                celik_withheld.push(name.clone());
            }
            // the reported value is the one of the conservative rule; the Celik value is beside it
            assert!((t.gci_fine.unwrap() - c.roy).abs() <= 1e-12 * c.roy.max(1.0), "{name}");
        }
        let ps = c.p.iter().map(|p| format!("{p:.3}")).collect::<Vec<_>>().join("/");
        table += &format!(
            "{:<4} {:<10} {:<32} {:<16} {:>8.4} {:>8.4} {:>8.4}   {:<5}  {:<5}  {}\n",
            q[0].id,
            q[0].group,
            name,
            ps,
            100.0 * c.celik,
            100.0 * c.roy,
            100.0 * c.err,
            if celik_covers { "yes" } else { "NO" },
            if roy_covers { "yes" } else { "NO" },
            t.status().chars().take(60).collect::<String>()
        );
    }
    println!("{table}");
    // without the gates: the exact-solution quantities that have an estimate (all but the expansion Mach number, which does not converge)
    assert_eq!(with_estimate, 16, "{table}");
    assert_eq!(roy_ok, 16, "the conservative rule covers every one of them\n{table}");
    // the clean set: the layer-0 quantities (nested structured grids, runs that reached their residual target)
    let layer0: Vec<Coverage> = quantities.iter().filter(|q| q[0].group == "layer0").filter_map(|q| coverage(q)).collect();
    assert_eq!(layer0.len(), 12, "{table}");
    assert_eq!(layer0.iter().filter(|c| c.roy >= c.err).count(), 12, "the rule covers 12 of 12\n{table}");
    assert_eq!(layer0.iter().filter(|c| c.celik >= c.err).count(), 7, "the formula of Celik et al. 7 of 12\n{table}");
    let margin = layer0.iter().map(|c| c.roy / c.err).fold(f64::INFINITY, f64::min);
    assert!(margin > 1.0 && margin < 1.02, "the smallest margin is the plate momentum thickness: {margin}");
    // the other 4 are not clean: layer 1 has an unconverged finest level (G4 would refuse it in a real run) and the d'Alembert
    // GCI is above 100 %, which covers an error of 100 % of |f1| trivially
    assert_eq!(celik_ok.len(), 11, "{table}");
    assert_eq!(
        celik_misses,
        ["cone M=2.35 wall_cp", "cone_sym_axis M=2.35 wall_cp", "plate M=0.2 theta_eta", "plate M=0.2 delta_star_eta_ue", "plate M=0.2 theta_eta_ue"],
        "{table}"
    );
    // with the gates: what the product reports. G6 refuses an order below 0.25 or above 10 (none of these quantities has one), so
    // every quantity with an estimate is reported, with the warning on the order where it is outside 0.5 to 3
    assert_eq!(reported.len(), 16, "{table}");
    assert_eq!(reported_roy, 16, "the reported GCI covers the actual error on all of them\n{table}");
    // the GCI of Celik et al. is beside it for the 9 whose order is in 0.5 to 3 (it covers 5 of them) and "not computed (G6)" for 7
    assert_eq!(celik_shown.len(), 9, "{table}");
    assert_eq!(celik_shown_covers, 5, "{table}");
    assert_eq!(
        celik_withheld,
        [
            "cone M=2.35 wall_cp",
            "cone M=2.35 wall_mach",
            "pm15 M=2.5 wall_p_ratio",
            "cone-cylinder M=2.35 alpha=0 cp_mean",
            "cone-cylinder M=2.35 alpha=0 cp_mean_0.4_0.9",
            "cone-cylinder M=2.35 alpha=0 cp_nearest_tip",
            "M=0.3 alpha=0 ca_alpha0"
        ],
        "{table}"
    );
    // the 7 that G6 used to refuse and the reported GCI now covers
    let newly: Vec<&String> = reported.iter().filter(|n| celik_withheld.contains(n)).collect();
    assert_eq!(newly.len(), 7);
}

/// The conservative rule on the cone Cp row the TR found 3.2 times above the GCI (p = 3.39, rule: Fs 3 and p = 2), and the plate
/// rows (orders 1.05 to 1.11: Fs 3 with the observed order).
#[test]
fn the_rows_the_celik_gci_failed_to_cover_and_what_the_rule_gives() {
    let quantities = exact_quantities();
    let get = |cond: &str, q: &str| quantities.iter().find(|x| x[0].condition == cond && x[0].quantity == q).unwrap();
    let cone = coverage(get("cone M=2.35", "wall_cp")).unwrap();
    assert!(cone.err > 3.0 * cone.celik && cone.err < 3.3 * cone.celik, "the true error is 3.2 times the Celik GCI: {} / {}", cone.err, cone.celik);
    assert!(cone.roy > 2.0 * cone.err, "the rule covers it with a factor {}", cone.roy / cone.err);
    let e = estimate(get("cone M=2.35", "wall_cp")[0].f, 2.0, 2.0, &GciCriteria::default()).unwrap();
    assert_eq!((e.conservative.fs, e.conservative.p), (3.0, 2.0));
    for q in ["theta_eta", "delta_star_eta_ue", "theta_eta_ue"] {
        let c = coverage(get("plate M=0.2", q)).unwrap();
        assert!(c.celik < c.err && c.roy >= c.err, "plate {q}: Celik {} rule {} error {}", c.celik, c.roy, c.err);
    }
    // the margin of the plate momentum thickness is 1.6 %: the rule covers it, narrowly
    let theta = coverage(get("plate M=0.2", "theta_eta")).unwrap();
    assert!(theta.roy / theta.err > 1.0 && theta.roy / theta.err < 1.05, "{}", theta.roy / theta.err);
}

/// The gates and the Celik column against the research screens on the 46 triplets. The research code refuses a triplet that is
/// not monotone (the same G5), and its notes flag an order below 0.5 or above 4. G6 of the product refuses an order below 0.25 or
/// above 10 and warns outside 0.5 to 3, where the GCI of Celik et al. is not computed ("not computed (G6)"); the reported GCI
/// is the conservative rule.
#[test]
fn the_gates_and_the_celik_column_against_the_research_flags() {
    let mut disagree = Vec::new();
    let (mut warned, mut refused, mut withheld) = (Vec::new(), Vec::new(), Vec::new());
    for r in rows() {
        let t = assess(&r);
        let research_flag = r.p < 0.5 || r.p > 4.0;
        assert_eq!(t.gate(Gate::G5).verdict, Verdict::Pass, "row {}: the research computed an order, so the sequence is monotone", r.id);
        assert_eq!(t.gate(Gate::G1).verdict, Verdict::Pass);
        // G6 refuses only the implausible orders
        let implausible = r.p < 0.25 || r.p > 10.0;
        assert_eq!(t.gate(Gate::G6).verdict == Verdict::Fail, implausible, "row {} (p {})", r.id, r.p);
        if implausible {
            refused.push(r.id.clone());
            assert!(!t.computed && t.gci_fine.is_none() && t.gci_celik.is_none());
            continue;
        }
        assert!(t.computed, "row {}: {}", r.id, t.status());
        let celik_withheld = !(0.5..=3.0).contains(&r.p);
        assert_eq!(t.gci_celik.is_none(), celik_withheld, "row {} (p {})", r.id, r.p);
        if celik_withheld {
            withheld.push(r.id.clone());
            if !research_flag {
                disagree.push(format!(
                    "{} {} / {} / {} / {} (p {:.3}, ratios {:.4} {:.4})",
                    r.id, r.source, r.condition, r.quantity, r.printed_order, r.p, r.r21, r.r32
                ));
            }
        }
        assert_eq!(t.warnings.iter().any(|w| w.starts_with("[IY-F544]")), celik_withheld, "row {}", r.id);
        if !t.warnings.iter().all(|w| ["[IY-F541]", "[IY-F540]", "[IY-F543]", "[IY-F544]", "[IY-F545]"].iter().any(|c| w.starts_with(c))) {
            panic!("unexpected warning {:?}", t.warnings);
        }
        if t.warnings.iter().any(|w| w.starts_with("[IY-F541]")) {
            warned.push(r.id.clone());
        }
        // the reported value is the rule's; the Celik value, where it is shown, is the research value (two identical bases)
        assert!(rel(t.gci_fine.unwrap(), r.gci_roy) < 1e-9, "row {}", r.id);
        if let Some(c) = t.gci_celik {
            assert!(rel(c, r.gci_fine) < 1e-9, "row {}", r.id);
        }
    }
    println!("rows refused by G6 (p < 0.25 or p > 10): {}", refused.join(" "));
    println!("rows whose Celik GCI is not computed (p outside 0.5 to 3), not flagged by the research notes: {disagree:?}");
    println!("rows with the warning on the order (|p - 2| > 1, p in [0.5, 1)): {}", warned.join(" "));
    // three research rows have an order below 0.25 (0.072, 0.066, 0.199): refused; nine have one below 0.5 and four above 4: flagged by the research and
    // withheld here too; p in (3, 4] (the cone Cp) is withheld here and not flagged by the research notes
    assert_eq!(refused, ["026", "042", "044"]);
    assert_eq!(disagree.len(), 1, "{disagree:?}");
    assert!(disagree[0].contains("wall_cp") && disagree[0].contains("3.39"), "{disagree:?}");
    assert_eq!(withheld.len(), 11, "{withheld:?}");
}

/// The table of the documentation (`doc/data/cfd/gci_exact_solution.csv`, written from the same rows by a script) agrees with the
/// numbers of the library: the order, both GCIs, the actual error, which rule covers it, and the gate on the order.
#[test]
fn the_documentation_table_of_the_exact_solution_rows_is_the_library_result() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../doc/data/cfd/gci_exact_solution.csv");
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let lines: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).skip(1).collect();
    let quantities = exact_quantities();
    assert_eq!(lines.len(), quantities.len());
    for (line, q) in lines.iter().zip(&quantities) {
        // the label is quoted and may hold commas: the other 7 fields are taken from the end
        let f: Vec<&str> = line.rsplitn(9, ',').collect();
        let (gates, rule_covers, celik_covers, err, rule, celik_raw, celik, p) = (f[0], f[1], f[2], f[3], f[4], f[5], f[6], f[7]);
        match coverage(q) {
            None => assert!(p.is_empty() && celik.is_empty() && gates.starts_with("no estimate"), "{line}"),
            Some(c) => {
                let near = |s: &str, v: f64| (s.parse::<f64>().unwrap() - 100.0 * v).abs() < 6e-5 + 1e-6 * 100.0 * v.abs();
                assert!(near(celik_raw, c.celik) && near(rule, c.roy) && near(err, c.err), "{line}: {} {} {}", c.celik, c.roy, c.err);
                // the Celik GCI is shown (and its coverage) only where the order of every basis is in 0.5 to 3
                let in_range = c.p.iter().all(|p| (0.5..=3.0).contains(p));
                assert_eq!(!celik.is_empty(), in_range, "{line}");
                assert_eq!(!celik_covers.is_empty(), in_range, "{line}");
                assert_eq!(p.split('/').count(), c.p.len(), "{line}");
                assert!(!in_range || (celik_covers == "yes") == (c.celik >= c.err), "{line}");
                assert_eq!(rule_covers == "yes", c.roy >= c.err, "{line}");
                let (warn_range, warn_two) = (c.p.iter().any(|p| !(0.5..=3.0).contains(p)), c.p.iter().any(|p| (0.5..1.0).contains(p)));
                let want = if warn_range {
                    "reported (warning: order outside 0.5 to 3)"
                } else if warn_two {
                    "pass (warning: order)"
                } else {
                    "pass"
                };
                assert_eq!(gates, want, "{line}");
            }
        }
    }
}
