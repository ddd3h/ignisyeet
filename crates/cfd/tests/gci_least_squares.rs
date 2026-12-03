// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! The least-squares uncertainty of Eça and Hoekstra (2014) (`cfd::gci::least_squares`): a cross-check against a separate
//! transcription of the paper, and its coverage of the true error on families with a known exact value (verification against
//! exact solutions, not validation).
//!
//! * `data/gci/ls_crosscheck.csv` (written by `data/gci/make_ls_crosscheck.py`, numpy only, no code shared with the Rust side)
//!   holds 61 series with the transcription's branch, order, selected fit, standard deviation, safety factor and uncertainty.
//! * The coverage tests build synthetic families (smooth order 2, order 1, mixed first and second order, noisy, oscillatory)
//!   with a fixed seed and count where `U(phi_1) >= |phi_1 - phi_0|`, beside the three-level GCI of the finest triplet.
//! * A real four-level family of a 10 deg cone at M 2.35 (Euler, unstructured tetrahedral meshes) against the Taylor-Maccoll
//!   value, every level.
//!
//! Run with `--nocapture` to print the tables.

use cfd::gci::{assess_series, least_squares, CaseState, FamilyGates, Gate, GateResult, GciCriteria, Iterative, LsCriteria, Ratios, Sample, Verdict};
use std::collections::HashMap;
use std::path::Path;

// ---------------------------------------------------------------------------------------------------------------------
// Cross-check

struct Fixture {
    id: String,
    values: Vec<f64>,
    sizes: Vec<f64>,
    branch: String,
    p: Option<f64>,
    fit: String,
    fit_margin: f64,
    sigma: f64,
    phi0: f64,
    data_range: f64,
    fs: f64,
    u: f64,
}

fn fixtures() -> Vec<Fixture> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/gci/ls_crosscheck.csv");
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap().split(',').collect();
    lines
        .map(|l| {
            let v: Vec<&str> = l.split(',').collect();
            assert_eq!(v.len(), head.len(), "{l}");
            let m: HashMap<&str, &str> = head.iter().copied().zip(v.iter().copied()).collect();
            let num = |k: &str| m[k].parse::<f64>().unwrap_or_else(|_| panic!("{k} of {l}"));
            let list = |k: &str| m[k].split(' ').map(|x| x.parse::<f64>().unwrap()).collect::<Vec<f64>>();
            Fixture {
                id: m["id"].into(),
                values: list("values"),
                sizes: list("sizes"),
                branch: m["branch"].into(),
                p: (!m["p"].is_empty()).then(|| num("p")),
                fit: m["fit"].into(),
                fit_margin: num("fit_margin"),
                sigma: num("sigma"),
                phi0: num("phi0"),
                data_range: num("data_range"),
                fs: num("fs"),
                u: num("u"),
            }
        })
        .collect()
}

#[test]
fn the_estimate_agrees_with_a_separate_transcription_of_the_paper() {
    let rows = fixtures();
    assert_eq!(rows.len(), 61);
    let mut worst_u = 0.0f64;
    let mut names_compared = 0;
    for r in &rows {
        let e = least_squares(&r.values, &r.sizes, &LsCriteria::default()).unwrap_or_else(|x| panic!("{}: {x}", r.id));
        assert_eq!(e.branch.name(), r.branch, "{}", r.id);
        match (e.p, r.p) {
            (Some(a), Some(b)) => assert!((a - b).abs() < 1e-6, "{}: p {a} against {b}", r.id),
            (None, None) => {}
            (a, b) => panic!("{}: p {a:?} against {b:?}", r.id),
        }
        assert_eq!(e.fs, r.fs, "{}", r.id);
        assert!((e.data_range - r.data_range).abs() <= 1e-14 * r.data_range, "{}", r.id);
        assert!((e.selected.sigma - r.sigma).abs() <= 1e-6 * r.data_range, "{}: sigma {} against {}", r.id, e.selected.sigma, r.sigma);
        let du = (e.u_fine() - r.u).abs() / r.u;
        worst_u = worst_u.max(du);
        assert!(du < 1e-6, "{}: U {} against {}", r.id, e.u_fine(), r.u);
        assert!((e.selected.phi0 - r.phi0).abs() < 1e-6 * r.data_range.max(r.phi0.abs() * 1e-3), "{}: phi0 {} against {}", r.id, e.selected.phi0, r.phi0);
        // the name of the selected fit, where the choice is not a tie of two fits that both pass through the data
        if r.sigma > 1e-6 * r.data_range && r.fit_margin > 1e-4 {
            assert_eq!(e.selected.name(), r.fit, "{}", r.id);
            names_compared += 1;
        }
    }
    println!("cross-check: {} series, largest relative difference of U {worst_u:.2e}, selected fit compared on {names_compared}", rows.len());
    assert!(names_compared >= 40, "{names_compared}");
}

// ---------------------------------------------------------------------------------------------------------------------
// Coverage of the true error on synthetic families

/// SplitMix64, uniform in [0, 1).
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^= z >> 31;
        (z >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn pass(g: Gate) -> GateResult {
    GateResult { gate: g, verdict: Verdict::Pass, reason: String::new(), detail: "not applicable to this study".into(), warnings: Vec::new() }
}

/// The reported GCI (conservative rule) of the finest triplet in the units of the value, when the triplet gates G1 and G4 to G7
/// let it through (G2 and G3 pass by construction, the iterative uncertainty is 0).
fn gci_of_finest_triplet(values: &[f64], h: &[f64]) -> Option<f64> {
    let samples: Vec<Sample> = values.iter().map(|&v| Sample { value: v, state: CaseState::Converged, iterative: Iterative::Known(0.0) }).collect();
    let r: Vec<f64> = h.windows(2).map(|w| w[1] / w[0]).collect();
    let ratios = Ratios { nominal: r.clone(), measured: Some(r) };
    let family: Vec<FamilyGates> = (0..values.len() - 2).map(|_| FamilyGates { g2: pass(Gate::G2), g3: pass(Gate::G3) }).collect();
    let t = assess_series(&samples, &ratios, &family, &GciCriteria::default()).remove(0);
    t.gci_fine.map(|g| g * values[0].abs())
}

struct Family {
    kind: &'static str,
    phi0: f64,
    values: Vec<f64>,
    h: Vec<f64>,
}

fn sizes(n: usize, r: f64) -> Vec<f64> {
    (0..n).map(|i| 0.1 * r.powi(i as i32)).collect()
}

/// The synthetic families of the coverage table, with a fixed seed.
fn synthetic() -> Vec<Family> {
    let mut out = Vec::new();
    let phi0 = 1.0;
    let shapes = [(4usize, 1.2f64), (4, 1.3), (4, 1.5), (4, 2.0), (5, 1.2), (5, 1.3), (5, 1.5), (5, 2.0), (6, 1.2), (6, 1.3), (6, 1.5), (6, 2.0)];
    for &(n, r) in &shapes {
        for c in [3.0, -3.0] {
            let h = sizes(n, r);
            out.push(Family { kind: "smooth p = 2", phi0, values: h.iter().map(|x| phi0 + c * x * x).collect(), h: h.clone() });
            out.push(Family { kind: "p = 1", phi0, values: h.iter().map(|x| phi0 + 0.3 * c * x).collect(), h });
        }
    }
    for &(n, r) in &shapes {
        for (c1, c2) in [(0.3, -0.5), (0.05, 3.0), (-0.3, 3.0), (0.15, 1.5)] {
            let h = sizes(n, r);
            out.push(Family { kind: "mixed h + h^2", phi0, values: h.iter().map(|x| phi0 + c1 * x + c2 * x * x).collect(), h });
        }
    }
    let mut rng = Rng(0x1d_2014_0106);
    for &(n, r) in &shapes {
        for a in [0.02, 0.05] {
            for _ in 0..10 {
                let h = sizes(n, r);
                let values = h
                    .iter()
                    .map(|x| {
                        let err = 3.0 * x * x;
                        phi0 + err * (1.0 + a * (2.0 * rng.next() - 1.0))
                    })
                    .collect();
                out.push(Family { kind: if a < 0.03 { "noisy 2 %" } else { "noisy 5 %" }, phi0, values, h });
            }
        }
    }
    for &(n, r) in &shapes {
        for p in [1.0, 2.0] {
            let h = sizes(n, r);
            let c = if p == 1.0 { 0.3 } else { 3.0 };
            let values = h.iter().enumerate().map(|(i, x)| phi0 + c * if i % 2 == 0 { 1.0 } else { -1.0 } * x.powf(p)).collect();
            out.push(Family { kind: "oscillatory", phi0, values, h });
        }
    }
    out
}

#[derive(Default)]
struct Tally {
    families: usize,
    ls_covers: usize,
    ls_ratios: Vec<f64>,
    gci_computed: usize,
    gci_covers: usize,
}

fn median(v: &mut [f64]) -> f64 {
    v.sort_by(f64::total_cmp);
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    }
}

#[test]
fn the_uncertainty_covers_the_true_error_of_the_synthetic_families() {
    let fams = synthetic();
    let mut by_kind: Vec<(&str, Tally)> = Vec::new();
    for f in &fams {
        let e = least_squares(&f.values, &f.h, &LsCriteria::default()).unwrap_or_else(|x| panic!("{}: {x}", f.kind));
        let err = (f.values[0] - f.phi0).abs();
        let gci = gci_of_finest_triplet(&f.values, &f.h);
        if !by_kind.iter().any(|(k, _)| *k == f.kind) {
            by_kind.push((f.kind, Tally::default()));
        }
        let t = &mut by_kind.iter_mut().find(|(k, _)| *k == f.kind).unwrap().1;
        t.families += 1;
        t.ls_covers += usize::from(e.u_fine() >= err);
        if e.u_fine() < err {
            println!(
                "not covered: {} n {} r {:.2} values {:?}: U {:.4e} error {:.4e} ({:.3}), fit {}, p {:?}, sigma {:.2e}, Delta {:.2e}, Fs {}, GCI {:?}",
                f.kind,
                f.h.len(),
                f.h[1] / f.h[0],
                f.values,
                e.u_fine(),
                err,
                e.u_fine() / err,
                e.selected.name(),
                e.p,
                e.selected.sigma,
                e.data_range,
                e.fs,
                gci.map(|g| g / err)
            );
        }
        t.ls_ratios.push(e.u_fine() / err);
        if let Some(g) = gci {
            t.gci_computed += 1;
            t.gci_covers += usize::from(g >= err);
        }
    }
    println!("| family | families | U covers | U / error: min | median | three-level GCI computed | GCI covers |");
    println!("|---|---|---|---|---|---|---|");
    let mut summary = Vec::new();
    for (k, t) in &mut by_kind {
        let min = t.ls_ratios.iter().copied().fold(f64::INFINITY, f64::min);
        let med = median(&mut t.ls_ratios);
        println!("| {k} | {} | {} | {min:.3} | {med:.3} | {} | {} |", t.families, t.ls_covers, t.gci_computed, t.gci_covers);
        summary.push((k.to_string(), t.families, t.ls_covers, t.gci_computed, t.gci_covers, min));
    }
    let total: usize = summary.iter().map(|s| s.1).sum();
    let covered: usize = summary.iter().map(|s| s.2).sum();
    println!("all: {covered} of {total} covered by U");
    // pinned: the counts per family (a change of the procedure shows here)
    let pinned: Vec<(String, usize, usize, usize, usize)> = summary.iter().map(|s| (s.0.clone(), s.1, s.2, s.3, s.4)).collect();
    let expect: Vec<(String, usize, usize, usize, usize)> = vec![
        ("smooth p = 2".into(), 24, 24, 24, 24),
        ("p = 1".into(), 24, 24, 24, 24),
        ("mixed h + h^2".into(), 48, 45, 36, 36),
        ("noisy 2 %".into(), 120, 120, 66, 66),
        ("noisy 5 %".into(), 120, 120, 35, 32),
        ("oscillatory".into(), 24, 24, 0, 0),
    ];
    assert_eq!(pinned, expect);
    // every exact power law of order 1 or 2 is covered by 1.25 times its error (the GCI limit of the procedure)
    for (k, _, _, _, _, min) in &summary {
        if k == "smooth p = 2" || k == "p = 1" {
            assert!(*min >= 1.25 * (1.0 - 1e-6), "{k}: {min}");
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------------
// A real four-level cone family: 10 deg half angle, M 2.35, Euler, against Taylor-Maccoll

struct Cone {
    quantity: &'static str,
    values: [f64; 4],
    cells: [f64; 4],
    exact: f64,
}

/// Level values of a 10 deg cone with a 0.3 m cylinder at M 2.35 (Euler, unstructured tetrahedral meshes of size factors 0.453,
/// 0.59, 0.768 and 1.0, finest first): the cone Cp is the mean over the wall nodes in windows of x / L_cone of the surface solution,
/// the flat-base axial force (wall marker only, the cone and the cylinder) the mean of the last 60 rows of the force history. The
/// exact values are the Taylor-Maccoll Cp and that Cp times the junction area ratio. The alpha = 0 cases of these levels are not
/// classified `converged`, and the two finer flat-base levels stopped at the iteration limit: the product would refuse the rows on
/// G4; the values check the estimator on real three-dimensional data with an exact value.
fn cone() -> [Cone; 3] {
    let fair = [2_070_060.0, 956_362.0, 446_964.0, 209_052.0];
    let flat = [1_652_798.0, 759_944.0, 354_544.0, 165_662.0];
    [
        Cone { quantity: "Cp, x/L 0.2 to 0.9", values: [0.09626, 0.09601, 0.09556, 0.09492], cells: fair, exact: 0.096731 },
        Cone { quantity: "Cp, x/L 0.4 to 0.9", values: [0.09642, 0.09630, 0.09603, 0.09552], cells: fair, exact: 0.096731 },
        Cone { quantity: "flat-base ca_cfd", values: [0.096111, 0.095718, 0.095164, 0.094389], cells: flat, exact: 0.096714 },
    ]
}

#[test]
fn the_real_cone_family_against_the_taylor_maccoll_value() {
    let factors = [0.453, 0.59, 0.768, 1.0];
    println!("| quantity | basis | fit | p | sigma | Delta | Fs | phi_0 | level | value | U [%] | true error [%] | U / error |");
    println!("|---|---|---|---|---|---|---|---|---|---|---|---|---|");
    let mut covered = Vec::new();
    for c in cone() {
        for (basis, h) in [("cells", c.cells.map(|n| (c.cells[0] / n).cbrt())), ("size_factor", factors)] {
            let e = least_squares(&c.values, &h, &LsCriteria::default()).unwrap();
            for i in 0..4 {
                let err = (c.values[i] - c.exact).abs();
                println!(
                    "| {} | {basis} | {} | {} | {:.3e} | {:.3e} | {} | {:.6} | L{} | {} | {:.3} | {:.3} | {:.2} |",
                    c.quantity,
                    e.selected.name(),
                    e.p.map_or("-".to_string(), |p| format!("{p:.3}")),
                    e.selected.sigma,
                    e.data_range,
                    e.fs,
                    e.selected.phi0,
                    i + 1,
                    c.values[i],
                    100.0 * e.u[i] / c.values[i].abs(),
                    100.0 * err / c.values[i].abs(),
                    e.u[i] / err
                );
                covered.push((c.quantity, basis, i, e.u[i] >= err));
            }
        }
    }
    // the finest level on the cell-count basis (what cfd-gci uses): covered for all three quantities
    for c in cone() {
        let h = c.cells.map(|n| (c.cells[0] / n).cbrt());
        let e = least_squares(&c.values, &h, &LsCriteria::default()).unwrap();
        assert!(e.u_fine() >= (c.values[0] - c.exact).abs(), "{}: U {} error {}", c.quantity, e.u_fine(), (c.values[0] - c.exact).abs());
    }
    let missed: Vec<String> = covered.iter().filter(|x| !x.3).map(|x| format!("{} {} L{}", x.0, x.1, x.2 + 1)).collect();
    println!("not covered: {missed:?}");
    assert_eq!(missed, Vec::<String>::new());
}
