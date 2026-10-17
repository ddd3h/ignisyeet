// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! The convergence classifier on real SU2 8.3 histories (no SU2 needed).
//!
//! Fixtures in `tests/data/convergence/` are `history.csv` files of Basic Finner runs on the virgo cluster
//! (L = 0.3 m, d = 0.03 m, Mach 1.832 to 3.734):
//!
//! * `euler_converged.csv`: Euler, sample CAD, M 2, alpha 4 deg (as SU2 wrote it).
//! * `euler_diverged.csv`: Euler, flat base, roll case at M 3.734, alpha 0 (as SU2 wrote it): the run was stopped
//!   by the runner after the residuals rose back.
//! * `rans_converged.csv`, `rans_sa_falling.csv`, `rans_stalled.csv`, `rans_limit_cycle.csv`: RANS, M 1.832 (the first
//!   three: the IY-TR-2026-01 levels; `rans_sa_falling` is the fine level at alpha 0, `rans_stalled` the coarse level
//!   at alpha 2 deg) and M 2.375 at alpha 2 deg (the last 800 of 4000 rows). Only `Inner_Iter`, the `rms[...]`
//!   residual columns and the total force and moment columns are kept; the `*_startup.csv` files are the residual
//!   columns of the first-order stage the case started from.
//! * `done_before_classification.json`: the `done.json` of `rans_sa_falling` as the runner wrote it before results
//!   carried a classification.
//!
//! `rans_sa_falling` and `rans_stalled` are judged at the row of the runner's stop decision (583 and 457), as in
//! the product.

use cfd::case::{CaseResult, ResidualPeak};
use cfd::convergence::{classify, Criteria, Reference, Run, Status};
use cfd::history::{History, StabilityKind};
use std::path::PathBuf;

fn data(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/convergence").join(name)
}

fn history(name: &str) -> History {
    History::read(&data(name)).unwrap_or_else(|e| panic!("{name}: {e}"))
}

/// Basic Finner: body length / reference length = 10; `stable_window` 200 (RANS) or 60 (Euler).
fn run(rans: bool, reference: Reference) -> Run {
    Run {
        window: if rans { 200 } else { 60 },
        budget: if rans { 4000 } else { 3000 },
        kind: StabilityKind::Pitch,
        length_ratio: 10.0,
        reference,
        target: (!rans).then_some(-6.0),
        aborted_diverging: false,
    }
}

#[test]
fn a_converged_euler_history_is_converged() {
    let h = history("euler_converged.csv");
    let c = classify(&h, h.rows.len(), &run(false, Reference::default()), &Criteria::default());
    assert_eq!(c.status, Status::Converged, "{}", c.reason);
    assert_eq!(c.equations.len(), 5);
    assert!(c.equations.iter().all(|e| e.dropped_enough()));
    assert!(c.max_half_range().unwrap() < 0.005);
}

#[test]
fn residuals_that_rose_back_are_a_divergence_without_a_log() {
    let h = history("euler_diverged.csv");
    let c = classify(&h, h.rows.len(), &run(false, Reference::default()), &Criteria::default());
    assert_eq!(c.status, Status::Diverged, "{}", c.reason);
    assert!(c.reason.contains("rms[RhoV] residual rose"), "{}", c.reason);
    assert!(!c.equations.is_empty());
}

#[test]
fn a_converged_rans_history_is_converged_with_every_equation() {
    let h = history("rans_converged.csv");
    let c = classify(&h, h.rows.len(), &run(true, Reference::default()), &Criteria::default());
    assert_eq!(c.status, Status::Converged, "{}", c.reason);
    let names: Vec<&str> = c.equations.iter().map(|e| e.name.as_str()).collect();
    assert_eq!(names, ["rms[Rho]", "rms[RhoU]", "rms[RhoV]", "rms[RhoW]", "rms[RhoE]", "rms[nu]"]);
    assert!(c.equations.iter().all(|e| e.dropped_enough()), "{c:?}");
}

/// The fine level of the IY-TR-2026-01 RANS family at alpha 0: the density residual fell 3.9 orders and the runner
/// stopped it as stalled, but the SA residual had fallen 0.8 orders and was still falling.
#[test]
fn the_sa_equation_decides_the_tr_rans_case_whose_density_dropped_four_orders() {
    let h = history("rans_sa_falling.csv");
    let cold =
        Reference::from_history(&history("rans_sa_falling_startup.csv")).merged(&Reference::from_peak(ResidualPeak { rho: -2.787476787, nu: -7.784185935 }));
    let c = classify(&h, 583, &run(true, cold), &Criteria::default());
    assert_eq!((c.status, c.rows_judged), (Status::Unfinished, 583), "{}", c.reason);
    let worst = c.worst_equation().unwrap();
    assert_eq!(worst.name, "rms[nu]");
    assert!(worst.drop.unwrap() > 0.7 && worst.drop.unwrap() < 1.0, "{worst:?}");
    // The density, with its drop of about 3.6 orders (worst of the last rows), is not what holds the case back.
    let rho = c.equations.iter().find(|e| e.name == "rms[Rho]").unwrap();
    assert!(rho.dropped_enough() && rho.drop.unwrap() > 3.0, "{rho:?}");
    // The coefficients themselves are flat to a fraction of a percent: the verdict is about the residual.
    assert!(c.max_half_range().unwrap() < 0.005, "{:?}", c.max_half_range());
    assert!(c.coefficients.iter().all(|k| k.uncertainty_rel.unwrap() < 0.02), "{:?}", c.coefficients);
}

/// The coarse level at alpha 2 deg: every flow equation stopped just short of the three orders it needs while the
/// coefficients are steady.
#[test]
fn flow_residuals_that_stop_short_of_their_drop_are_a_stall() {
    let h = history("rans_stalled.csv");
    let c = classify(&h, 457, &run(true, Reference::from_peak(ResidualPeak { rho: -3.612909611, nu: -5.166802473 })), &Criteria::default());
    assert_eq!(c.status, Status::Stalled, "{}", c.reason);
    let worst = c.worst_equation().unwrap();
    assert!(worst.drop.unwrap() > 2.0 && worst.drop.unwrap() < 3.0 && !worst.dropped_enough(), "{worst:?}");
    assert!(c.max_half_range().unwrap() < 0.005);
}

#[test]
fn a_periodic_oscillation_with_flat_residuals_is_a_limit_cycle() {
    let h = history("rans_limit_cycle.csv");
    let cold = Reference::from_history(&history("rans_limit_cycle_startup.csv"));
    let c = classify(&h, h.rows.len(), &run(true, cold), &Criteria::default());
    assert_eq!(c.status, Status::LimitCycle, "{}", c.reason);
    let cfx = c.coefficients.iter().find(|k| k.name == "CFx").unwrap();
    assert!(cfx.half_range.unwrap() > 0.03 && cfx.crossings >= 4, "{cfx:?}");
    assert!(c.reason.contains("oscillates about a steady mean"), "{}", c.reason);
}

#[test]
fn a_result_stored_before_the_classification_loads_as_unknown() {
    let text = std::fs::read_to_string(data("done_before_classification.json")).unwrap();
    assert!(!text.contains("convergence"));
    let r: CaseResult = serde_json::from_str(&text).expect("an old done.json still loads");
    assert_eq!(r.convergence.status, Status::Unknown);
    assert!(r.convergence.is_blank());
    // The fields of the old verdict are untouched.
    assert!(r.stalled && !r.converged && r.iterations == 605);
}

/// `rans_markers.csv`: the history of a real RANS case (Basic Finner, M 1.293, alpha 2 deg, 404 rows) with the per-marker
/// force columns SU2 writes for `MARKER_MONITORING= ( wall, base )` (`AERO_COEFF_SURF`). The monitored total is their sum.
#[test]
fn the_force_on_one_marker_has_an_iterative_uncertainty_by_the_estimator_of_the_classification() {
    use cfd::convergence::column_evidence;
    let h = history("rans_markers.csv");
    let criteria = Criteria::default();
    let c = classify(&h, h.rows.len(), &run(true, Reference::default()), &criteria);
    let total = c.coefficients.iter().find(|k| k.name == "CFx").expect("the classification judges CFx");
    // the same estimator on the judged column gives the evidence the classification holds (the horizon is recorded as a whole
    // number of iterations, which changes the change still to come in the fourth digit)
    let again = column_evidence(&h, "CFx", &c, &criteria).unwrap();
    assert_eq!((again.mean, again.trend_significant), (total.mean, total.trend_significant));
    let (a, b) = (again.uncertainty.unwrap(), total.uncertainty.unwrap());
    assert!((a - b).abs() < 1e-3 * b, "{a} against {b}");
    // the parts add up to the total (the history holds wall and base)
    let (wall, base) = (column_evidence(&h, "CFx(wall)", &c, &criteria).unwrap(), column_evidence(&h, "CFx(base)", &c, &criteria).unwrap());
    let sum = wall.mean.unwrap() + base.mean.unwrap();
    assert!((sum - total.mean.unwrap()).abs() < 1e-9, "{sum} against {}", total.mean.unwrap());
    for part in [&wall, &base] {
        let (u, m) = (part.uncertainty.unwrap(), part.mean.unwrap());
        assert!(u.is_finite() && u > 0.0 && u / m.abs() < 0.1, "{part:?}");
    }
    // a column that is not there, and a classification without a window
    assert!(column_evidence(&h, "CFx(fin)", &c, &criteria).is_none());
    assert!(column_evidence(&h, "CFx(wall)", &cfd::convergence::Classification::default(), &criteria).is_none());
}
