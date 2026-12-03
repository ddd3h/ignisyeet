// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Provenance and per-node quality of a CFD table: which nodes are computed, interpolated, empirical or extrapolated,
//! and how well the cases behind them converged.
//!
//! The record is built from what the table builders consumed ([`crate::table`], [`crate::general`]), not from the raw
//! case list: a Mach column without a usable angle, a failed case and the mirror images of the general builder all change
//! which cases a node depends on.
//!
//! # Origin of a node
//!
//! For a node of the table grid (Mach `M`, angle of attack `a`, and sideslip `b` for a general table):
//!
//! * **extrapolated**: `M` is outside the Mach range of the usable columns. The table holds the value of the edge column
//!   there (the CFD data is never extrapolated in Mach).
//! * **empirical**: `M` is inside the range, but the angle is above the highest computed angle of one of the two Mach
//!   columns around `M` (a general table: outside the rectangle of computed angles). The builders continue the CFD value
//!   of the edge with the shape of the Barrowman model there (`table::beyond_solved`, the offset-matched model of the
//!   general builder).
//! * **computed**: `M` and the angle are those of a CFD case (a mirror image counts: it is the same flow).
//! * **interpolated**: everything else, between computed nodes. A case that failed and was bridged is a hole in the
//!   case matrix, not a node of its own: the nodes around it are interpolated across the hole. The origin says how the
//!   value was made, and across a hole it is still interpolation (a hole at the highest angle of a column lowers the
//!   highest computed angle, and the nodes above it are empirical). That the value rests on a case that failed is
//!   recorded apart from the origin, see below.
//!
//! # Convergence status of a node: measured, not assumed
//!
//! The values of a node depend on more cases than the corners of the cell around it. The slope at zero angle of a Mach
//! column comes from its two lowest computed angles and sets the normal-force slope, the centre of pressure and the
//! damping sums at every angle of that Mach number; the monotone cubics (PCHIP) along the angle and across Mach reach the
//! neighbouring cases; the alpha mode combines mirror pairs and subtracts the zero-angle case; the general builder
//! completes the cases by the mirror symmetries. Instead of following these rules, [`dependence`] measures the
//! dependence through the real table builder: it changes each coefficient of one case, builds the table again, and marks the
//! nodes that move by at least [`INFLUENCE_THRESHOLD`] of the case's change (the influences of the coefficients added,
//! over several sizes of the change: the builders are not linear). The status of a node is the worst status of the cases
//! it depends on. A node that no case reaches has no status.
//!
//! The status of a RANS case with coefficients is the worse of the classification of its history and its RANS verdict
//! ([`case_status`]): a case accepted with a stalled residual, as a limit cycle or kept without meeting the acceptance rule is
//! not `converged` for its nodes, whatever its history was classified. The status of an Euler case is the classification of
//! its history. The counts of the record follow the same status.
//!
//! The roll pairs (`roll_damping`) enter the roll damping `clp` only; they are not cases of the table's coefficients and
//! are not part of the dependence.
//!
//! # A node that rests on a failed case
//!
//! A case that failed has no coefficients; the table is built without it and bridges it from the cases around it. The
//! nodes there are numbers that nothing was computed for, and they depend on the missing case in the sense that they
//! would be other numbers had it come out. [`hole_dependence`] measures that dependence the same way, through the real
//! builder: it gives a failed case coefficients (the values the table has at its position, [`fill_holes`],
//! [`fill_holes_general`]), builds the table with it, changes each coefficient of the case and marks the nodes that move
//! by at least [`INFLUENCE_THRESHOLD`] of the change. This is done with the failed case alone inserted and the other
//! failed cases still missing (the definition), and with all of them inserted (the only way to judge a case that cannot
//! be inserted alone, such as a Mach column that failed altogether); a node takes the worst rank of the two. Nodes that
//! are bridged across one failed case through another would otherwise carry only the rank of the one held fixed. The
//! nodes get the status of the failed case and the mark `bridged`. The status of a failed case is the classification of
//! the history it left, and at least `unknown`: a case without coefficients is never `converged` for the nodes bridged
//! over it. The dependence on the cases that have coefficients is measured as before, against the table that was
//! built, and the two results are joined ([`axisym_status`], [`general_status`]): the status of a node is the worst of
//! the two, and `bridged` is set where a failed case reaches it.
//!
//! In `alpha_mode = "mirror"` a failed case whose mirror partner converged does not leave a hole: the table takes the
//! partner's value (less the zero-angle case). The nodes there keep the origin `computed`, and they carry the failed
//! case's status, because the odd part of a mirror pair is the average of both partners and would change had the failed
//! one come out.
//!
//! A failed case at the highest angle of its Mach column also moves nodes by its presence alone (the continuation above
//! the column starts from the inserted case, not from the highest case that converged). A few of those nodes differ from
//! the bridged table by little more than 1e-3 and are not flagged: the limit of the method is the influence threshold,
//! as for the cases that have coefficients.

use crate::config::{AlphaMode, ShapeSymmetry};
use crate::convergence::Status;
use crate::forces::{axial_terms, BodyCoeffs, BodyCoeffs6};
use crate::general::{GeneralInput, SolvedPoint6};
use crate::table::SolvedPoint;
use aero::quality::{CaseCounts, ComputedHull, Convergence, NodeQuality, Origin, QualityMap, INFLUENCE_THRESHOLD};
use aero::AeroTable;
use std::collections::BTreeSet;
use std::sync::atomic::{AtomicUsize, Ordering};

/// Tolerance of node and case positions (the grid is built as `lo + (hi - lo) i / n`).
const EPS: f64 = 1e-9;

/// The relative changes of a case that [`dependence`] tries (each up and down): the steps of the cubic limiter and of the
/// slope fallback of the builders fall at different sizes, so an error of 3 % reaches nodes that one of 1 % does not.
const STEPS: [f64; 5] = [0.01, 0.02, 0.05, 0.10, 0.20];

/// The convergence status of the CFD stage as the status of the table record.
pub fn convergence_of(s: Status) -> Convergence {
    match s {
        Status::Converged => Convergence::Converged,
        Status::Unfinished => Convergence::Unfinished,
        Status::Stalled => Convergence::Stalled,
        Status::LimitCycle => Convergence::LimitCycle,
        Status::Diverged => Convergence::Diverged,
        Status::Unknown => Convergence::Unknown,
    }
}

/// A case of the matrix (without the roll pairs) as the runner left it.
#[derive(Debug, Clone, Copy)]
pub struct RawCase {
    pub mach: f64,
    pub alpha_deg: f64,
    pub beta_deg: f64,
    /// The case produced coefficients (a failed case did not).
    pub has_result: bool,
    pub status: Convergence,
}

impl RawCase {
    /// The rank of the status for [`dependence`]; 0 for a case without coefficients (it cannot change anything).
    pub fn rank(&self) -> u8 {
        if self.has_result {
            self.status.rank()
        } else {
            0
        }
    }

    /// The rank a failed case gives to the nodes that rest on it ([`hole_dependence`]); 0 for a case with coefficients.
    /// The status of the history the failed case left, and at least `unknown`: the case produced no coefficients, so the
    /// nodes bridged over it are not "converged" whatever its history looked like (a case can fail on a cut output file
    /// after a history that was classified `converged`).
    pub fn hole_rank(&self) -> u8 {
        if self.has_result {
            0
        } else {
            self.status.rank().max(Convergence::Unknown.rank())
        }
    }
}

/// The RANS verdict of a case with coefficients as a status (`rans_verdict` of `cfd_cases.csv`): `stalled` (accepted with a
/// stalled residual), `limit_cycle` (accepted as a limit cycle), `unfinished` (`not_converged`: kept without meeting the
/// acceptance rule) or `converged`. A stalled result carries `limit_cycle` as well (its coefficients are averaged), so `stalled`
/// is asked first. `None` for a result without a RANS verdict (Euler, whose acceptance is not a verdict on the history: a case
/// that stops practically converged has a history classified `converged`).
pub fn rans_acceptance(r: &crate::case::CaseResult) -> Option<Convergence> {
    verdict_status(crate::runner::rans_verdict_name(Some(r)))
}

/// A `rans_verdict` of `cfd_cases.csv` as a status (see [`rans_acceptance`]); `None` for an empty one (Euler, a failed case).
pub fn verdict_status(verdict: &str) -> Option<Convergence> {
    match verdict {
        "" => None,
        "converged" => Some(Convergence::Converged),
        "stalled" => Some(Convergence::Stalled),
        "limit_cycle" => Some(Convergence::LimitCycle),
        _ => Some(Convergence::Unfinished),
    }
}

/// The status of a case from the classification of its history and its RANS verdict (`None`: none, Euler): the worse of the
/// two by [`Convergence::rank`], the classification alone without a verdict. [`case_status`] of a run and the G4 gate of
/// `cfd-gci` (from `cfd_cases.csv`) both take it.
pub fn combined_status(class: Convergence, verdict: Option<Convergence>) -> Convergence {
    match verdict {
        Some(v) if v.rank() > class.rank() => v,
        _ => class,
    }
}

/// The status a case gives the nodes that depend on it, and the status every count of converged cases takes. A RANS case:
/// the worse (by [`Convergence::rank`]) of the classification of its history and its RANS verdict ([`rans_acceptance`]), so it
/// is converged only when both say so (a stalled, limit-cycle or `not_converged` verdict is not converged whatever the
/// history was classified). Any other case (Euler): the classification of its history, so an Euler case kept as practically
/// converged (`accepted` in `cfd_cases.csv`) with a history classified `converged` is converged. A failed case has no
/// verdict and keeps the classification of the history it left ([`RawCase::hole_rank`] raises it for the nodes bridged over
/// it).
pub fn case_status(r: &crate::runner::CaseOutcome) -> Convergence {
    combined_status(convergence_of(r.convergence().status), r.result.as_ref().and_then(rans_acceptance))
}

/// The cases of the matrix as the table builders see them: the roll cases (alpha = beta = 0 at a roll rate) leave the
/// table's coefficients alone and are left out. The status of a case is [`case_status`].
pub fn raw_cases(results: &[crate::runner::CaseOutcome]) -> Vec<RawCase> {
    results
        .iter()
        .filter(|r| !r.spec.is_roll())
        .map(|r| RawCase { mach: r.spec.mach, alpha_deg: r.spec.alpha_deg, beta_deg: r.spec.beta_deg, has_result: r.result.is_some(), status: case_status(r) })
        .collect()
}

/// The number of cases per status of a run ([`case_status`]; failed cases are classified from the history they left, and
/// counted as `failed` too): the counts of the table record. Every case of the run is counted, the roll cases of
/// `roll_damping` included (unlike [`raw_cases`]: no node depends on them).
pub fn run_case_counts(results: &[crate::runner::CaseOutcome]) -> CaseCounts {
    case_counts(results.iter().map(|r| (r.result.is_none(), case_status(r))))
}

/// Number of cases per status (failed cases are classified from the history they left, and counted as `failed` too).
pub fn case_counts(cases: impl IntoIterator<Item = (bool, Convergence)>) -> CaseCounts {
    let mut c = CaseCounts::default();
    for (failed, s) in cases {
        c.add(s);
        if failed {
            c.failed += 1;
        }
    }
    c
}

// ---------------------------------------------------------------- dependence

/// The coefficients of a case of an axisymmetric table (`cn`, `ca`, the nose moment) and of a general table (`cx`, `cy`,
/// `cz`, `cl`, `cm`, `cn`).
pub const POINT_COMPONENTS: usize = 3;
pub const POINT6_COMPONENTS: usize = 6;

/// A case with coefficient `comp` moved by the relative step `rel` (`rel (1 + |value|)`; negative: down).
pub fn perturb_point(p: &SolvedPoint, comp: usize, rel: f64) -> SolvedPoint {
    let d = |v: f64| v + rel * (1.0 + v.abs());
    let mut c = p.coeffs;
    if let Some(c) = c.as_mut() {
        match comp {
            0 => c.cn = d(c.cn),
            1 => c.ca = d(c.ca),
            _ => c.mom = d(c.mom),
        }
    }
    SolvedPoint { coeffs: c, ..*p }
}

/// [`perturb_point`] for a six-component case.
pub fn perturb_point6(p: &SolvedPoint6, comp: usize, rel: f64) -> SolvedPoint6 {
    let d = |v: f64| v + rel * (1.0 + v.abs());
    let mut c = p.coeffs;
    if let Some(c) = c.as_mut() {
        match comp {
            0 => c.cx = d(c.cx),
            1 => c.cy = d(c.cy),
            2 => c.cz = d(c.cz),
            3 => c.cl = d(c.cl),
            4 => c.cm = d(c.cm),
            _ => c.cn = d(c.cn),
        }
    }
    SolvedPoint6 { coeffs: c, ..*p }
}

/// The largest relative change `|a - b| / (1 + |a|)` of the stored values of a node (infinite when a value is not a number).
pub fn node_change(a: &[f64], b: &[f64]) -> f64 {
    if a.len() != b.len() {
        return f64::INFINITY;
    }
    a.iter().zip(b).map(|(x, y)| (x - y).abs() / (1.0 + x.abs())).fold(0.0, |m, c| if c.is_nan() { f64::INFINITY } else { m.max(c) })
}

/// The status rank of every node of `base`: the highest rank among the cases the node depends on (0: no case).
///
/// The influence of a case on a node is the largest relative change of the node's stored values divided by the relative
/// change of the case that caused it. The coefficients of a case can each be off in their own direction (the centre of
/// pressure, a ratio of two of them, moves only when they differ), so each coefficient is changed alone and the
/// influences add up: the worst case of the errors of one case. For each coefficient the largest influence over the
/// steps in [`STEPS`] (1 to 20 %, up and down) counts: the builders are not linear (the monotone cubics limit their
/// slopes, the slope at zero angle falls back to a secant, the axial force is clamped at zero), so a small step does not
/// tell where a large error reaches, the union over the steps does. A node depends on the case when the influence reaches
/// [`INFLUENCE_THRESHOLD`].
///
/// **The threshold is a soft line.** The influence is sampled at five sizes of the error and is not monotone in the size
/// (the slope limiters of the cubics switch at some size), so a node whose influence is within a factor of about 1.5 of
/// the threshold may or may not be flagged, and a given error can move such a node past the line when the sampled
/// sizes did not. Nodes beyond twice the threshold are always flagged (the checks of the tests count them at 1 and at 2
/// times the threshold, over several seeds).
///
/// `points` are the cases as the builder takes them (before the alpha mode and the mirror completion, which are part of
/// `build`), `ranks[k]` the status rank of case `k` ([`RawCase::rank`], 0: no coefficients), `components` the number of
/// coefficients of a case and `perturb(case, coefficient, rel)` the case with one coefficient moved. A build that fails
/// cannot be judged: all nodes get the rank then. The cases run on all available cores.
///
/// Cost: `10 x components` table builds per case with coefficients (see the timing tests); the CFD run itself takes hours.
pub fn dependence<P: Clone + Send + Sync>(
    base: &AeroTable,
    points: &[P],
    ranks: &[u8],
    components: usize,
    perturb: &(dyn Fn(&P, usize, f64) -> P + Sync),
    build: &(dyn Fn(&[P]) -> Option<AeroTable> + Sync),
) -> Vec<u8> {
    dependence_many(base.rows(), &[Scenario { base, points, ranks }], components, perturb, build)
}

/// A table, the cases it was built from and the status rank of each (0: not judged): one run of [`dependence`].
struct Scenario<'a, P> {
    base: &'a AeroTable,
    points: &'a [P],
    ranks: &'a [u8],
}

/// [`dependence`] over several scenarios at once, joined by the worst rank per node. The (case, coefficient) tasks of all
/// scenarios share the cores, so a few cases in each of a few scenarios still keep every core busy. `n` is the number of
/// nodes of every base.
fn dependence_many<P: Clone + Send + Sync>(
    n: usize,
    scenarios: &[Scenario<P>],
    components: usize,
    perturb: &(dyn Fn(&P, usize, f64) -> P + Sync),
    build: &(dyn Fn(&[P]) -> Option<AeroTable> + Sync),
) -> Vec<u8> {
    /// What is known of one case while its coefficients are being judged.
    struct Slot {
        /// The sum over the coefficients judged so far of the largest influence on every node (empty until the first).
        influence: Vec<f64>,
        left: usize,
        failed: bool,
    }
    // The cases to judge: (scenario, case).
    let units: Vec<(usize, usize)> = scenarios
        .iter()
        .enumerate()
        .flat_map(|(s, sc)| (0..sc.points.len().min(sc.ranks.len())).filter(move |&k| sc.ranks[k] > 0).map(move |k| (s, k)))
        .collect();
    // One task per coefficient of every case, taken in order, so that few cases still keep every core busy.
    let tasks: Vec<(usize, usize)> = (0..units.len()).flat_map(|u| (0..components).map(move |c| (u, c))).collect();
    let slots: Vec<std::sync::Mutex<Slot>> =
        units.iter().map(|_| std::sync::Mutex::new(Slot { influence: Vec::new(), left: components, failed: false })).collect();
    let threads = std::thread::available_parallelism().map_or(1, |t| t.get()).min(tasks.len()).max(1);
    let next = AtomicUsize::new(0);
    let worst_rank = Convergence::Diverged.rank();
    let parts: Vec<Vec<u8>> = std::thread::scope(|sc| {
        let handles: Vec<_> = (0..threads)
            .map(|_| {
                sc.spawn(|| {
                    let mut out = vec![0u8; n];
                    while let Some(&(u, comp)) = tasks.get(next.fetch_add(1, Ordering::Relaxed)) {
                        let (s, k) = units[u];
                        let Scenario { base, points, ranks } = &scenarios[s];
                        let mut best = vec![0.0f64; n];
                        let mut failed = false;
                        for rel in STEPS.iter().flat_map(|&st| [st, -st]) {
                            let mut pts = points.to_vec();
                            pts[k] = perturb(&points[k], comp, rel);
                            match build(&pts) {
                                Some(t) if t.rows() == n => {
                                    for (node, b) in best.iter_mut().enumerate() {
                                        *b = b.max(node_change(base.node_values(node), t.node_values(node)) / rel.abs());
                                    }
                                }
                                _ => failed = true,
                            }
                        }
                        let mut slot = slots[u].lock().unwrap_or_else(|e| e.into_inner());
                        if slot.influence.is_empty() {
                            slot.influence = vec![0.0; n];
                        }
                        slot.influence.iter_mut().zip(&best).for_each(|(i, b)| *i += b);
                        slot.failed |= failed;
                        slot.left -= 1;
                        if slot.left == 0 {
                            // The last coefficient of the case: its nodes get its rank, and the sums are released.
                            let influence = std::mem::take(&mut slot.influence);
                            for (node, r) in out.iter_mut().enumerate() {
                                if slot.failed || influence[node] >= INFLUENCE_THRESHOLD {
                                    *r = (*r).max(ranks[k]);
                                }
                            }
                        }
                    }
                    out
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap_or_else(|_| vec![worst_rank; n])).collect()
    });
    let mut out = vec![0u8; n];
    for p in parts {
        for (o, r) in out.iter_mut().zip(p) {
            *o = (*o).max(r);
        }
    }
    out
}

/// `f(0)`, `f(1)`, ... `f(count - 1)` computed on all available cores, in order.
fn parallel_map<T: Send>(count: usize, f: &(dyn Fn(usize) -> T + Sync)) -> Vec<T> {
    let threads = std::thread::available_parallelism().map_or(1, |t| t.get()).min(count).max(1);
    let next = AtomicUsize::new(0);
    let mut done: Vec<(usize, T)> = std::thread::scope(|sc| {
        let handles: Vec<_> = (0..threads)
            .map(|_| {
                sc.spawn(|| {
                    let mut mine = Vec::new();
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        if i >= count {
                            break mine;
                        }
                        mine.push((i, f(i)));
                    }
                })
            })
            .collect();
        handles.into_iter().flat_map(|h| h.join().unwrap_or_default()).collect()
    });
    done.sort_by_key(|d| d.0);
    done.into_iter().map(|d| d.1).collect()
}

// ---------------------------------------------------------------- failed cases

/// The bit of a status byte (the value of a node in [`dependence`], [`axisym_status`] and [`general_status`]) that marks
/// a node resting on a failed case; the other bits hold the status rank. It is the bit of the node code of the quality
/// map ([`aero::quality::BRIDGED_BIT`]), so that the maps take the byte as it is.
pub const BRIDGED: u8 = aero::quality::BRIDGED_BIT;

/// The status rank of a status byte (without [`BRIDGED`]).
pub fn rank_of(status: u8) -> u8 {
    status & !BRIDGED
}

/// Joins the status of the nodes by the cases that have coefficients (`cases`, from [`dependence`]) with that by the
/// failed cases (`holes`, from [`hole_dependence`]): the worst status of the two, and [`BRIDGED`] where a failed case
/// reaches the node.
pub fn join_status(cases: Vec<u8>, holes: Vec<u8>) -> Vec<u8> {
    cases.into_iter().zip(holes).map(|(c, h)| c.max(rank_of(h)) | (h & BRIDGED)).collect()
}

/// The most failed cases that are judged one at a time ([`hole_dependence`]); the others only in the table with all of
/// them filled. The cases with the highest status come first.
pub const SINGLE_INSERT_LIMIT: usize = 32;

/// The failed cases judged together in one round (their tables are held in memory at the same time).
const SINGLE_INSERT_ROUND: usize = 8;

/// The status of the nodes that rest on the failed cases: for each node the highest of `hole_ranks`
/// ([`RawCase::hole_rank`], 0 for the cases that have coefficients) over the failed cases that move it, with
/// [`BRIDGED`] set, and 0 for a node no failed case reaches.
///
/// `points` are the cases as they are (the failed ones without coefficients) and `filled` the same cases with every
/// failed case given coefficients ([`fill_holes`]). A node depends on a failed case when it would change had that case
/// come out, **the other failed cases still missing**; that is measured twice and the worst rank per node counts:
///
/// * with **one failed case inserted** (its filled coefficients) and the others missing: the table is built and then
///   again with each coefficient of the case changed ([`dependence`]: the same steps and the same influence threshold as
///   for a case that has coefficients). This is the definition. It is run for the [`SINGLE_INSERT_LIMIT`] failed cases of
///   highest status; a case that cannot be inserted alone (a Mach column that failed altogether leaves the table without
///   it) is left to the second measurement;
/// * with **all failed cases inserted**: the filled cases are fixed knots of the interpolants while one of them is
///   changed. This is the only way to judge a case that cannot be inserted alone, and it reaches the nodes of cases
///   beyond the limit. Alone it would be wrong for neighbours of different status: the nodes that are bridged across
///   one failed case through the other would carry only the rank of the one held fixed.
///
/// Both answers are relative to the tables with the failed cases inserted, which differ a little from the table that was
/// built (a case on the bridged curve is a node of the interpolants that the bridge did not have). `n` is the number of
/// nodes. A build that fails cannot be judged: all nodes get the worst rank.
///
/// Cost: `1 + 10 x components` table builds for the table with all filled, and the same for each case inserted alone;
/// the single tables of a round are held at the same time ([`SINGLE_INSERT_ROUND`] of them).
pub fn hole_dependence<P: Clone + Send + Sync>(
    n: usize,
    points: &[P],
    filled: &[P],
    hole_ranks: &[u8],
    components: usize,
    perturb: &(dyn Fn(&P, usize, f64) -> P + Sync),
    build: &(dyn Fn(&[P]) -> Option<AeroTable> + Sync),
) -> Vec<u8> {
    let worst = hole_ranks.iter().copied().max().unwrap_or(0);
    if worst == 0 {
        return vec![0; n];
    }
    let Some(base) = build(filled).filter(|t| t.rows() == n) else { return vec![worst | BRIDGED; n] };
    // The failed cases that are inserted alone, the highest status first (a case of low status cannot hide a worse one).
    let mut holes: Vec<usize> = (0..hole_ranks.len().min(points.len())).filter(|&k| hole_ranks[k] > 0).collect();
    holes.sort_by_key(|&k| std::cmp::Reverse(hole_ranks[k]));
    holes.truncate(SINGLE_INSERT_LIMIT);
    let only_k = |k: usize| -> Vec<u8> { (0..hole_ranks.len()).map(|i| if i == k { hole_ranks[k] } else { 0 }).collect() };
    let mut out = vec![0u8; n];
    let mut union = |found: Vec<u8>| out.iter_mut().zip(found).for_each(|(o, r)| *o = (*o).max(r));
    for (round, chunk) in holes.chunks(SINGLE_INSERT_ROUND).enumerate() {
        // Each case alone: its points and the table they make (None: the table cannot be built without the other cases).
        let alone: Vec<(Vec<P>, Vec<u8>, Option<AeroTable>)> = parallel_map(chunk.len(), &|i| {
            let k = chunk[i];
            let mut pts = points.to_vec();
            pts[k] = filled[k].clone();
            let table = build(&pts).filter(|t| t.rows() == n);
            (pts, only_k(k), table)
        });
        let mut scenarios: Vec<Scenario<P>> =
            alone.iter().filter_map(|(pts, ranks, table)| table.as_ref().map(|base| Scenario { base, points: pts, ranks })).collect();
        if round == 0 {
            scenarios.push(Scenario { base: &base, points: filled, ranks: hole_ranks });
        }
        union(dependence_many(n, &scenarios, components, perturb, build));
    }
    out.into_iter().map(|r| if r > 0 { r | BRIDGED } else { 0 }).collect()
}

fn sign(x: f64) -> f64 {
    if x > 0.0 {
        1.0
    } else if x < 0.0 {
        -1.0
    } else {
        0.0
    }
}

/// The empirical increments of the axial force of a table at Mach `mach` and total angle `alpha_rad`: what the table adds
/// to the CFD axial coefficient (power off).
pub fn axial_parts(flow: crate::config::FlowModel, fin_edges_in_cfd: bool, base_from_cfd: bool, model: &aero::AeroModel, mach: f64, alpha_rad: f64) -> f64 {
    let t = axial_terms(flow, fin_edges_in_cfd, base_from_cfd, model, mach, alpha_rad, 0.0);
    t.ca_off - t.floor_off
}

/// The case matrix of an axisymmetric table (before the alpha mode) with every failed case given the coefficients that
/// `table`, built without it, has at its position.
///
/// The table holds the normal force, the nose moment and the axial force at the total angle; the case gets them with the
/// sign of its angle (the CFD axial coefficient is the table's `ca_off` less the empirical increments `parts(mach,
/// alpha_rad)`). The alpha mode combines a case with the zero-angle case of its Mach number (`mirror`: the pair
/// `+alpha`/`-alpha` is averaged after the zero-angle values are subtracted; `offset`: they are subtracted), so the case
/// is given the zero-angle values on top, and the alpha mode then gives back the value the table has. Where the
/// zero-angle case failed too it counts as zero, as the alpha mode takes it.
pub fn fill_holes(points: &[SolvedPoint], table: &AeroTable, mode: AlphaMode, parts: &dyn Fn(f64, f64) -> f64) -> Vec<SolvedPoint> {
    let zero = |m: f64| points.iter().find(|p| p.mach == m && p.alpha_deg == 0.0).and_then(|p| p.coeffs);
    points
        .iter()
        .map(|p| {
            if p.coeffs.is_some() {
                return *p;
            }
            let a = p.alpha_deg.abs().to_radians();
            let t = table.probe(p.mach, a);
            let (c0, m0) = if mode == AlphaMode::Single { (0.0, 0.0) } else { zero(p.mach).map_or((0.0, 0.0), |z| (z.cn, z.mom)) };
            let s = sign(p.alpha_deg);
            SolvedPoint { coeffs: Some(BodyCoeffs { cn: c0 + s * t.cn, ca: t.ca_off - parts(p.mach, a), mom: m0 + s * t.cn * t.xcp }), ..*p }
        })
        .collect()
}

/// The case matrix of a general table with every failed case given the coefficients that `table`, built without it, has
/// at its position (`inp.points` are the cases, `inp.model` and the flags the table was built with).
///
/// The side force, the moments and the normal force are the table's (the table holds the values after the zero-angle
/// values of the `mirror` and `offset` modes are subtracted, so those are added back); the axial coefficient is the
/// table's power-off axial coefficient less the empirical increments at the total angle.
pub fn fill_holes_general(inp: &GeneralInput, table: &AeroTable) -> Vec<SolvedPoint6> {
    let subtract = inp.offset || inp.average;
    let zero = |m: f64| inp.points.iter().find(|p| p.mach == m && p.alpha_deg == 0.0 && p.beta_deg == 0.0).and_then(|p| p.coeffs);
    inp.points
        .iter()
        .map(|p| {
            if p.coeffs.is_some() {
                return *p;
            }
            let (ar, br) = (p.alpha_deg.to_radians(), p.beta_deg.to_radians());
            let t = table.probe6(p.mach, ar, br);
            let total = (ar.cos() * br.cos()).clamp(-1.0, 1.0).acos();
            let parts = axial_parts(inp.flow, inp.fin_edges_in_cfd, inp.base_from_cfd, inp.model, p.mach, total.min(std::f64::consts::PI - total));
            let z = if subtract { zero(p.mach) } else { None }.unwrap_or(BodyCoeffs6 { cx: 0.0, cy: 0.0, cz: 0.0, cl: 0.0, cm: 0.0, cn: 0.0 });
            let zl = if inp.shape == ShapeSymmetry::None { 0.0 } else { z.cl };
            let c = BodyCoeffs6 { cx: t.cx_off + parts, cy: t.cy + z.cy, cz: t.cz + z.cz, cl: t.cl + zl, cm: t.cm + z.cm, cn: t.cn + z.cn };
            SolvedPoint6 { coeffs: Some(c), ..*p }
        })
        .collect()
}

/// The status of every node of an axisymmetric table (see [`dependence`] and [`hole_dependence`]): the worst status of
/// the cases it depends on, with [`BRIDGED`] where a failed case reaches it.
///
/// `base` is the table that was built from `points` (the cases before the alpha mode `mode`, `cases` the same cases as
/// [`RawCase`]s), `parts(mach, alpha_rad)` the empirical increments of the axial force ([`axial_parts`]) and `build`
/// builds the table of a set of cases (alpha mode included). The failed cases are filled for the dependence on them
/// ([`fill_holes`]); without a failed case the answer is that of [`dependence`] alone.
pub fn axisym_status(
    base: &AeroTable,
    points: &[SolvedPoint],
    cases: &[RawCase],
    mode: AlphaMode,
    parts: &dyn Fn(f64, f64) -> f64,
    build: &(dyn Fn(&[SolvedPoint]) -> Option<AeroTable> + Sync),
) -> Vec<u8> {
    let ranks: Vec<u8> = cases.iter().map(RawCase::rank).collect();
    let real = dependence(base, points, &ranks, POINT_COMPONENTS, &perturb_point, build);
    let hole_ranks: Vec<u8> = cases.iter().map(RawCase::hole_rank).collect();
    if hole_ranks.iter().all(|&r| r == 0) {
        return real;
    }
    let filled = fill_holes(points, base, mode, parts);
    join_status(real, hole_dependence(base.rows(), points, &filled, &hole_ranks, POINT_COMPONENTS, &perturb_point, build))
}

/// [`axisym_status`] for a general table: `inp` is the input `base` was built from, `cases` its cases as [`RawCase`]s
/// (the same order as `inp.points`) and `build` builds the table of a set of cases.
pub fn general_status(base: &AeroTable, inp: &GeneralInput, cases: &[RawCase], build: &(dyn Fn(&[SolvedPoint6]) -> Option<AeroTable> + Sync)) -> Vec<u8> {
    let ranks: Vec<u8> = cases.iter().map(RawCase::rank).collect();
    let real = dependence(base, inp.points, &ranks, POINT6_COMPONENTS, &perturb_point6, build);
    let hole_ranks: Vec<u8> = cases.iter().map(RawCase::hole_rank).collect();
    if hole_ranks.iter().all(|&r| r == 0) {
        return real;
    }
    let filled = fill_holes_general(inp, base);
    join_status(real, hole_dependence(base.rows(), inp.points, &filled, &hole_ranks, POINT6_COMPONENTS, &perturb_point6, build))
}

fn status_of_rank(r: u8) -> Option<Convergence> {
    Convergence::from_rank(r)
}

/// The Mach columns around `mach`: `(lower, upper, exactly_on_one, outside)`.
fn mach_bracket(machs: &[f64], mach: f64) -> (usize, usize, bool, bool) {
    let n = machs.len();
    if mach < machs[0] - EPS {
        return (0, 0, false, true);
    }
    if mach > machs[n - 1] + EPS {
        return (n - 1, n - 1, false, true);
    }
    let hi = machs.partition_point(|&m| m < mach - EPS).min(n - 1);
    if (machs[hi] - mach).abs() <= EPS {
        return (hi, hi, true, false);
    }
    (hi.saturating_sub(1), hi, false, false)
}

// ---------------------------------------------------------------- axisymmetric

/// One usable Mach column: the angles of attack the builder interpolates along.
#[derive(Debug, Clone, PartialEq)]
pub struct Column {
    pub mach: f64,
    /// Ascending angle of attack \[deg\] of the points with coefficients (negative angles of the `single` and `offset`
    /// alpha modes included).
    pub alphas: Vec<f64>,
}

impl Column {
    /// Highest computed angle of attack.
    fn alpha_max(&self) -> f64 {
        self.alphas.last().copied().unwrap_or(0.0)
    }
}

/// The usable columns of an axisymmetric table from the points the builder consumed (`points`, after the alpha mode).
/// `usable_machs` are the Mach numbers of the columns the builder used (`TableFill::slopes`).
pub fn axisym_columns(points: &[SolvedPoint], usable_machs: &[f64]) -> Vec<Column> {
    let mut cols: Vec<Column> = Vec::new();
    for &m in usable_machs {
        let mut alphas: Vec<f64> = points.iter().filter(|p| p.mach == m && p.coeffs.is_some()).map(|p| p.alpha_deg).collect();
        alphas.sort_by(|p, q| p.partial_cmp(q).unwrap_or(std::cmp::Ordering::Equal));
        if alphas.iter().any(|&a| a > 0.0) {
            cols.push(Column { mach: m, alphas });
        }
    }
    cols.sort_by(|a, b| a.mach.partial_cmp(&b.mach).unwrap_or(std::cmp::Ordering::Equal));
    cols
}

/// The quality map and the computed hull of an axisymmetric table on the grid `machs` x `alphas` (degrees).
/// `status` holds the status of every node ([`axisym_status`]: the status rank, and [`BRIDGED`] for a node that rests on
/// a failed case).
pub fn axisym_map(machs: &[f64], alphas: &[f64], cols: &[Column], status: &[u8]) -> (QualityMap, ComputedHull) {
    if cols.is_empty() {
        return (QualityMap::uniform(Origin::Model, machs.len() * alphas.len()), ComputedHull::default());
    }
    let cm: Vec<f64> = cols.iter().map(|c| c.mach).collect();
    let mut nodes = Vec::with_capacity(machs.len() * alphas.len());
    for (i, &m) in machs.iter().enumerate() {
        let (lo, hi, on, outside) = mach_bracket(&cm, m);
        for (j, &a) in alphas.iter().enumerate() {
            let beyond = [&cols[lo], &cols[hi]].iter().any(|c| a > c.alpha_max() + EPS);
            let origin = if outside {
                Origin::Extrapolated
            } else if beyond {
                Origin::Empirical
            } else if on && cols[lo].alphas.iter().any(|&p| (p - a).abs() <= EPS) {
                Origin::Computed
            } else {
                Origin::Interpolated
            };
            let s = status.get(i * alphas.len() + j).copied().unwrap_or(0);
            nodes.push(NodeQuality::new(origin, status_of_rank(rank_of(s))).with_bridged(s & BRIDGED != 0));
        }
    }
    let hull =
        ComputedHull { mach: Some([cm[0], cm[cm.len() - 1]]), alpha_deg: Some([0.0, cols.iter().map(Column::alpha_max).fold(0.0, f64::max)]), beta_deg: None };
    (QualityMap::from_nodes(nodes), hull)
}

// ---------------------------------------------------------------- general

fn key(a: f64, b: f64) -> (i64, i64) {
    ((a * 1e6).round() as i64, (b * 1e6).round() as i64)
}

/// One usable Mach column of a general table: the completed (alpha, beta) points the builder interpolates.
#[derive(Debug, Clone)]
pub struct GColumn {
    pub mach: f64,
    /// Bounding rectangle of the completed points `[alpha_min, alpha_max, beta_min, beta_max]` \[deg\].
    region: [f64; 4],
    keys: BTreeSet<(i64, i64)>,
}

/// The usable columns of a general table. `usable_machs` are the Mach numbers of the columns the builder used
/// (`GeneralFill::slopes`); the completion by the mirror symmetries follows `crate::general`.
pub fn general_columns(raw: &[RawCase], usable_machs: &[f64], shape: ShapeSymmetry) -> Vec<GColumn> {
    let (mz, my) = match shape {
        ShapeSymmetry::Axisymmetric => (true, true),
        ShapeSymmetry::PitchPlane => (false, true),
        _ => (false, false),
    };
    let mut out = Vec::new();
    for &m in usable_machs {
        let mut keys = BTreeSet::new();
        for c in raw.iter().filter(|c| c.has_result && c.mach == m) {
            keys.insert(key(c.alpha_deg, c.beta_deg));
            if mz {
                keys.insert(key(-c.alpha_deg, c.beta_deg));
            }
            if my {
                keys.insert(key(c.alpha_deg, -c.beta_deg));
            }
            if mz && my {
                keys.insert(key(-c.alpha_deg, -c.beta_deg));
            }
        }
        if keys.is_empty() {
            continue;
        }
        let mut region = [f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY];
        for &(a, b) in &keys {
            let (ad, bd) = (a as f64 * 1e-6, b as f64 * 1e-6);
            region = [region[0].min(ad), region[1].max(ad), region[2].min(bd), region[3].max(bd)];
        }
        out.push(GColumn { mach: m, region, keys });
    }
    out.sort_by(|a, b| a.mach.partial_cmp(&b.mach).unwrap_or(std::cmp::Ordering::Equal));
    out
}

/// The quality map and the computed hull of a general table on the grid `machs` x `alphas` x `betas` (degrees).
/// `status` holds the status of every node ([`general_status`]: the status rank, and [`BRIDGED`] for a node that rests on
/// a failed case).
pub fn general_map(machs: &[f64], alphas: &[f64], betas: &[f64], cols: &[GColumn], status: &[u8]) -> (QualityMap, ComputedHull) {
    if cols.is_empty() {
        return (QualityMap::uniform(Origin::Model, machs.len() * alphas.len() * betas.len()), ComputedHull::default());
    }
    let cm: Vec<f64> = cols.iter().map(|c| c.mach).collect();
    let mut nodes = Vec::with_capacity(machs.len() * alphas.len() * betas.len());
    for (i, &m) in machs.iter().enumerate() {
        let (lo, hi, on, outside) = mach_bracket(&cm, m);
        for (j, &a) in alphas.iter().enumerate() {
            for (k, &b) in betas.iter().enumerate() {
                let beyond = [&cols[lo], &cols[hi]].iter().any(|c| {
                    let r = c.region;
                    (a - a.clamp(r[0], r[1])).abs() > EPS || (b - b.clamp(r[2], r[3])).abs() > EPS
                });
                let origin = if outside {
                    Origin::Extrapolated
                } else if beyond {
                    Origin::Empirical
                } else if on && cols[lo].keys.contains(&key(a, b)) {
                    Origin::Computed
                } else {
                    Origin::Interpolated
                };
                let node = (i * alphas.len() + j) * betas.len() + k;
                let s = status.get(node).copied().unwrap_or(0);
                nodes.push(NodeQuality::new(origin, status_of_rank(rank_of(s))).with_bridged(s & BRIDGED != 0));
            }
        }
    }
    let span = |f: fn(&GColumn) -> [f64; 2]| {
        let lo = cols.iter().map(|c| f(c)[0]).fold(f64::INFINITY, f64::min);
        let hi = cols.iter().map(|c| f(c)[1]).fold(f64::NEG_INFINITY, f64::max);
        [lo, hi]
    };
    let hull = ComputedHull {
        mach: Some([cm[0], cm[cm.len() - 1]]),
        alpha_deg: Some(span(|c| [c.region[0], c.region[1]])),
        beta_deg: Some(span(|c| [c.region[2], c.region[3]])),
    };
    (QualityMap::from_nodes(nodes), hull)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::{AlphaMode, FlowModel};
    use crate::forces::{BodyCoeffs, BodyCoeffs6};
    use aero::{AeroModel, AeroOptions, Extrapolation};
    use geom::sample::SampleRocket;
    use geom::{extract, ExtractOptions};

    fn model(mach_max: f64, mach_step: f64) -> AeroModel {
        let g = extract(&SampleRocket::default().mesh(), &ExtractOptions::default()).unwrap();
        AeroModel::new(g, AeroOptions { mach_max, mach_step, alpha_max_deg: 24.0, alpha_step_deg: 2.0, ..Default::default() })
    }

    /// Analytic axisymmetric case (CN odd in alpha, the centre of pressure moving with Mach).
    fn coeffs(m: f64, a: f64) -> BodyCoeffs {
        let cn = (2.0 + 0.3 * m) * (2.0 * a.to_radians()).sin();
        BodyCoeffs { cn, ca: 0.2 + 0.1 * m + 0.002 * a * a, mom: cn * (1.0 + 0.05 * m) }
    }

    fn matrix(machs: &[f64], alphas: &[f64], has_result: impl Fn(f64, f64) -> bool) -> Vec<SolvedPoint> {
        machs
            .iter()
            .flat_map(|&m| alphas.iter().map(move |&a| (m, a)))
            .map(|(m, a)| SolvedPoint { mach: m, alpha_deg: a, coeffs: has_result(m, a).then(|| coeffs(m, a)) })
            .collect()
    }

    /// Builds the table of `pts` as the CFD stage does (alpha mode, then the builder).
    fn build_axisym(pts: &[SolvedPoint], model: &AeroModel, mode: AlphaMode) -> Option<(AeroTable, Vec<SolvedPoint>, Vec<f64>)> {
        let (p, _) = crate::table::apply_alpha_mode(pts, mode);
        let (t, fill) = crate::table::build_from_points(&p, model, FlowModel::Euler, "h".into(), Extrapolation::Linear).ok()?;
        Some((t, p, fill.slopes.iter().map(|s| s.0).collect()))
    }

    /// Status ranks of the nodes with the status `ranks` per case, measured through the builder.
    fn measure(pts: &[SolvedPoint], ranks: &[u8], model: &AeroModel, mode: AlphaMode) -> Vec<u8> {
        let (base, _, _) = build_axisym(pts, model, mode).unwrap();
        let build = |p: &[SolvedPoint]| build_axisym(p, model, mode).map(|r| r.0);
        dependence(&base, pts, ranks, POINT_COMPONENTS, &perturb_point, &build)
    }

    /// The cases of `pts` as the runner reports them: a case without coefficients failed with the status `failed`, the
    /// others have the status `status(case)`.
    fn raw_of(pts: &[SolvedPoint], failed: Convergence, status: impl Fn(&SolvedPoint) -> Convergence) -> Vec<RawCase> {
        pts.iter()
            .map(|p| RawCase {
                mach: p.mach,
                alpha_deg: p.alpha_deg,
                beta_deg: 0.0,
                has_result: p.coeffs.is_some(),
                status: if p.coeffs.is_some() { status(p) } else { failed },
            })
            .collect()
    }

    /// The empirical increments of the axial force of the tables [`build_axisym`] makes (Euler, base from CFD).
    fn euler_parts(model: &AeroModel) -> impl Fn(f64, f64) -> f64 + '_ {
        move |m, a| axial_parts(FlowModel::Euler, false, true, model, m, a)
    }

    /// The table of `pts` and the status of its nodes by every case, the failed ones included, measured through the
    /// builder ([`axisym_status`]).
    fn status_axisym(pts: &[SolvedPoint], cases: &[RawCase], model: &AeroModel, mode: AlphaMode) -> (AeroTable, Vec<u8>) {
        let (base, _, _) = build_axisym(pts, model, mode).unwrap();
        let build = |p: &[SolvedPoint]| build_axisym(p, model, mode).map(|r| r.0);
        let st = axisym_status(&base, pts, cases, mode, &euler_parts(model), &build);
        (base, st)
    }

    fn at(q: &QualityMap, machs: &[f64], alphas: &[f64], m: f64, a: f64) -> NodeQuality {
        let i = machs.iter().position(|&x| (x - m).abs() < 1e-9).unwrap();
        let j = alphas.iter().position(|&x| (x - a).abs() < 1e-9).unwrap();
        q.node(i * alphas.len() + j).unwrap()
    }

    const MACHS: [f64; 3] = [0.5, 1.0, 2.0];
    const ALPHAS: [f64; 4] = [0.0, 4.0, 8.0, 12.0];

    /// The relative size of the changes of an independent check ([`nudge`], [`nudge6`] move a coefficient by at most this).
    const NUDGE: f64 = 0.12;

    /// The nodes that a change of a case by the relative size `rel` moves noticeably: by at least the influence threshold
    /// of the change. The check of the map: the map must flag every one of them.
    fn influenced(base: &AeroTable, moved: &AeroTable, rel: f64) -> Vec<bool> {
        (0..base.rows()).map(|i| node_change(base.node_values(i), moved.node_values(i)) >= INFLUENCE_THRESHOLD * rel).collect()
    }

    /// A deterministic generator of numbers in [0, 1) for the random errors of the checks.
    struct Lcg(u64);

    impl Lcg {
        fn next(&mut self) -> f64 {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((self.0 >> 11) as f64) / ((1u64 << 53) as f64)
        }

        /// A signed relative error of 0.5 to 15.5 %.
        fn error(&mut self) -> f64 {
            (if self.next() < 0.5 { -1.0 } else { 1.0 }) * (0.005 + 0.15 * self.next())
        }
    }

    #[test]
    fn a_synthetic_case_set_with_a_hole_and_an_unconverged_point() {
        // Cases Mach 0.5, 1.0, 2.0 x alpha 0, 4, 8, 12. The case (1.0, 8) is stalled, (2.0, 4) failed (a hole) and left a
        // history that could not be classified.
        let m = model(2.5, 0.25);
        let pts = matrix(&MACHS, &ALPHAS, |m, a| (m, a) != (2.0, 4.0));
        let cases = raw_of(&pts, Convergence::Unknown, |p| if (p.mach, p.alpha_deg) == (1.0, 8.0) { Convergence::Stalled } else { Convergence::Converged });
        let (t, p, usable) = build_axisym(&pts, &m, AlphaMode::Single).unwrap();
        assert_eq!(usable, MACHS);
        let cols = axisym_columns(&p, &usable);
        assert_eq!(cols[2].alphas, [0.0, 8.0, 12.0], "the failed case is a hole");
        let (_, status) = status_axisym(&pts, &cases, &m, AlphaMode::Single);
        let (machs, alphas) = (&t.meta.machs, &t.meta.alphas_deg);
        let (q, hull) = axisym_map(machs, alphas, &cols, &status);
        assert_eq!(q.len(), machs.len() * alphas.len());
        let n = |mach, a| at(&q, machs, alphas, mach, a);
        let (conv, stalled, unknown) = (Some(Convergence::Converged), Some(Convergence::Stalled), Some(Convergence::Unknown));
        // The stalled case: computed, with its own status. The failed case sits in another Mach column and does not reach
        // the nodes of this one (the table holds the column's own values at its Mach number).
        assert_eq!(n(1.0, 8.0), NodeQuality::new(Origin::Computed, stalled));
        // The slope at zero angle of the Mach 1.0 column comes from its two lowest positive angles (4 and 8 deg) and sets
        // the normal-force slope and the damping at every angle: even the zero-angle node depends on the stalled case.
        assert_eq!(n(1.0, 0.0), NodeQuality::new(Origin::Computed, stalled));
        assert_eq!(n(1.0, 12.0), NodeQuality::new(Origin::Computed, stalled));
        // The cubics reach across Mach: the nodes between 0.5 and 2.0 depend on the stalled case, and on the failed one too
        // (its status ranks below the stalled one, the mark says that it reaches them).
        assert_eq!(n(1.5, 2.0), NodeQuality::new(Origin::Interpolated, stalled).with_bridged(true));
        assert_eq!(n(0.75, 6.0), NodeQuality::new(Origin::Interpolated, stalled).with_bridged(true));
        // A node on a column of its own depends on that column only.
        assert_eq!(n(0.5, 4.0), NodeQuality::new(Origin::Computed, conv));
        // The failed case is a hole: its node is interpolated across it, and it rests on the failed case: the status of the
        // node is the failed case's (`unknown`: its history could not be classified), not the converged one of the
        // neighbouring cases that it is interpolated from.
        assert_eq!(n(2.0, 4.0), NodeQuality::new(Origin::Interpolated, unknown).with_bridged(true));
        // The failed case sits in the column, and the zero-angle slope of the column comes from the two lowest positive
        // angles: every node of the column depends on the failed case, the computed ones too.
        assert_eq!(n(2.0, 12.0), NodeQuality::new(Origin::Computed, unknown).with_bridged(true));
        assert_eq!(n(2.0, 8.0), NodeQuality::new(Origin::Computed, unknown).with_bridged(true));
        // Above the highest computed angle the model continues the CFD value of the edge.
        assert_eq!(n(0.5, 14.0), NodeQuality::new(Origin::Empirical, conv));
        // Outside the computed Mach range the table holds the edge column, which rests on the failed case.
        assert_eq!(n(0.0, 0.0), NodeQuality::new(Origin::Extrapolated, conv));
        assert_eq!(n(2.5, 4.0), NodeQuality::new(Origin::Extrapolated, unknown).with_bridged(true));
        assert_eq!((hull.mach, hull.alpha_deg, hull.beta_deg), (Some([0.5, 2.0]), Some([0.0, 12.0]), None));
        // The status is never `bridged` where the failed case does not reach.
        let marked = q.bridged_count();
        assert!(marked > 0 && marked < q.len(), "{marked} of {}", q.len());
    }

    /// A case perturbed differently from [`dependence`] (another direction and size), for the independent check.
    fn nudge(p: &SolvedPoint) -> SolvedPoint {
        SolvedPoint { coeffs: p.coeffs.map(|c| BodyCoeffs { cn: c.cn * 1.05 + 0.01, ca: c.ca * 1.05 + 0.01, mom: c.mom * 1.12 + 0.01 }), ..*p }
    }

    /// A transonic-looking field that is not monotone: a bump in CNa and CA around Mach 1.05, the centre of pressure
    /// moving forward through it, and the normal force bending over with the angle. The builders branch on such data (the
    /// cubic limiter, the fallback of the slope at zero angle).
    fn bump(m: f64, a: f64) -> BodyCoeffs {
        let bump = (-((m - 1.05) / 0.3).powi(2)).exp();
        let cn = (2.2 + 0.5 * bump + 0.15 * m) * (2.0 * a.to_radians()).sin() * (1.0 - 0.004 * a);
        let xcp = 1.05 + 0.04 * m - 0.12 * bump;
        BodyCoeffs { cn, ca: 0.18 + 0.30 * bump + 0.05 * m + 0.0015 * a * a, mom: cn * xcp }
    }

    /// A random error of a case, as an engineer would see it from an unconverged run: every coefficient off by its own
    /// 0.5 to 15.5 % (the sign random). Returns the case and the largest relative error.
    fn random_error(p: &SolvedPoint, rng: &mut Lcg) -> (SolvedPoint, f64) {
        let c = p.coeffs.unwrap();
        let (e1, e2, e3) = (rng.error(), rng.error(), rng.error());
        let d = |v: f64, e: f64| v + e * (1.0 + v.abs());
        (SolvedPoint { coeffs: Some(BodyCoeffs { cn: d(c.cn, e1), ca: d(c.ca, e2), mom: d(c.mom, e3) }), ..*p }, e1.abs().max(e2.abs()).max(e3.abs()))
    }

    /// The map against random errors of every case of the non-monotone field: the nodes that an error moves by at least
    /// the influence threshold of its size are flagged, those moved by twice that always, over several seeds of the errors.
    /// (The steps of a single size, 1 % up and down, miss about 2 % of the node changes of such errors, up to 9 % of the
    /// table for one case; the steps from 1 to 20 % miss none at twice the threshold.) The threshold is a soft line: the
    /// influence of a case on a node is not monotone in the size of the error (the slope limiters of the cubics switch),
    /// so a node whose influence is within a factor of 1.5 of the line can be moved past it by one error and not by
    /// another. One seed in five has a node or two there; none is beyond twice the line.
    #[test]
    fn no_error_of_a_case_reaches_a_node_the_map_misses_axisymmetric() {
        let g = extract(&SampleRocket::default().mesh(), &ExtractOptions::default()).unwrap();
        let m = AeroModel::new(g, AeroOptions { mach_max: 3.0, mach_step: 0.05, alpha_max_deg: 24.0, alpha_step_deg: 2.0, ..Default::default() });
        let machs = [0.3, 0.6, 0.8, 0.95, 1.1, 1.3, 1.6, 2.0, 2.5, 3.0];
        let alphas = [0.0, 2.0, 4.0, 8.0, 12.0, 16.0];
        let pts: Vec<SolvedPoint> =
            machs.iter().flat_map(|&mm| alphas.iter().map(move |&a| SolvedPoint { mach: mm, alpha_deg: a, coeffs: Some(bump(mm, a)) })).collect();
        let (base, _, _) = build_axisym(&pts, &m, AlphaMode::Single).unwrap();
        let seeds = [777u64, 1, 2, 3, 4];
        let mut rngs: Vec<Lcg> = seeds.iter().map(|&s| Lcg(s)).collect();
        // Per seed: nodes moved by the threshold, left unflagged at the threshold, left unflagged at twice it.
        let mut tally = vec![(0usize, 0usize, 0usize); seeds.len()];
        let mut flagged_sum = 0;
        for k in 0..pts.len() {
            let ranks: Vec<u8> = (0..pts.len()).map(|i| if i == k { Convergence::Stalled.rank() } else { 0 }).collect();
            let flagged = measure(&pts, &ranks, &m, AlphaMode::Single);
            flagged_sum += flagged.iter().filter(|&&r| r == Convergence::Stalled.rank()).count();
            for (rng, t) in rngs.iter_mut().zip(tally.iter_mut()) {
                for _ in 0..6 {
                    let mut v = pts.clone();
                    let (changed, size) = random_error(&pts[k], rng);
                    v[k] = changed;
                    let (t1, _, _) = build_axisym(&v, &m, AlphaMode::Single).unwrap();
                    let (moved, clearly) = (influenced(&base, &t1, size), influenced(&base, &t1, 2.0 * size));
                    let unflagged = |i: usize| flagged[i] != Convergence::Stalled.rank();
                    t.0 += moved.iter().filter(|&&x| x).count();
                    t.1 += (0..base.rows()).filter(|&i| moved[i] && unflagged(i)).count();
                    t.2 += (0..base.rows()).filter(|&i| clearly[i] && unflagged(i)).count();
                }
            }
        }
        eprintln!(
            "ORACLE axisymmetric over {} seeds: (moved, unflagged at the threshold, unflagged at twice it) {tally:?}, a case flags {:.1} % of the table",
            seeds.len(),
            100.0 * flagged_sum as f64 / (pts.len() * base.rows()) as f64
        );
        for (seed, t) in seeds.iter().zip(&tally) {
            assert!(t.0 > 0);
            assert_eq!(t.2, 0, "seed {seed}: nodes moved by twice the threshold of an error without being flagged ({} moved)", t.0);
            assert!(t.1 * 1000 < t.0, "seed {seed}: {} of {} nodes moved by the threshold are not flagged", t.1, t.0);
        }
    }

    /// The threshold, the steps and the sum over the coefficients, on a table that is built by hand from two cases of two
    /// numbers each (the change of a case adds the relative step to one of its numbers).
    #[test]
    fn a_node_depends_on_a_case_only_when_it_moves_by_the_influence_threshold_of_the_change() {
        use aero::table::TableMeta;
        use aero::AeroCoeffs;
        let meta = TableMeta { ref_area: 0.01, ref_diameter: 0.1, length: 1.5, machs: vec![0.0, 1.0], alphas_deg: vec![0.0, 5.0], ..Default::default() };
        // Four nodes with the value 1 (a change of w is an influence of w / 2: the change is divided by 1 + |value|):
        //  node 0: 0.05 x[0] of case 0                       -> influence 0.025, depends on case 0
        //  node 1: 0.005 x[0] of case 0, 0.05 x[1] of case 1 -> case 0 is below the threshold (0.0025), case 1 is not
        //  node 2: 0.2 x[0] of case 0, but only when |x[0]| >= 0.1 (a branch of a builder): found by the 10 and 20 % steps
        //  node 3: 0.012 (x[0] + x[1]) of case 0             -> 0.006 for each number, 0.012 together: depends on case 0
        let build = |x: &[[f64; 2]]| {
            Some(AeroTable::from_fn(meta.clone(), |m, a| {
                let shift = match (m as usize) * 2 + (a / 5.0) as usize {
                    0 => 0.05 * x[0][0],
                    1 => 0.005 * x[0][0] + 0.05 * x[1][1],
                    2 if x[0][0].abs() >= 0.1 => 0.2 * x[0][0],
                    3 => 0.012 * (x[0][0] + x[0][1]),
                    _ => 0.0,
                };
                AeroCoeffs { cn: 1.0 + shift, ..Default::default() }
            }))
        };
        let cases = [[0.0, 0.0], [0.0, 0.0]];
        let base = build(&cases).unwrap();
        let perturb = |p: &[f64; 2], comp: usize, rel: f64| {
            let mut q = *p;
            q[comp] += rel;
            q
        };
        let (stalled, unfinished) = (Convergence::Stalled.rank(), Convergence::Unfinished.rank());
        let st = dependence(&base, &cases, &[stalled, unfinished], 2, &perturb, &build);
        assert_eq!(st, [stalled, unfinished, stalled, stalled], "{st:?}");
        // Without the second case node 1 depends on nothing: the 0.0025 of case 0 is below the threshold.
        let st = dependence(&base, &cases, &[stalled, 0], 2, &perturb, &build);
        assert_eq!(st, [stalled, 0, stalled, stalled], "{st:?}");
    }

    /// Every node that a change of one case moves noticeably is flagged with that case's status: the check that the map
    /// under-reported (the corners of the cell) is gone. The change here differs from the ones that make the map.
    fn no_changed_node_is_missed(pts: &[SolvedPoint], model: &AeroModel, mode: AlphaMode) {
        let (base, _, _) = build_axisym(pts, model, mode).unwrap();
        let (mut changed_total, mut missed_total, mut flagged_total) = (0, 0, 0);
        for k in (0..pts.len()).filter(|&k| pts[k].coeffs.is_some()) {
            // Only case k counts (the others have rank 0): the nodes with its rank are the nodes it reaches.
            let ranks: Vec<u8> = pts
                .iter()
                .enumerate()
                .map(|(i, p)| {
                    if p.coeffs.is_none() {
                        0
                    } else if i == k {
                        Convergence::Stalled.rank()
                    } else {
                        0
                    }
                })
                .collect();
            let flagged = measure(pts, &ranks, model, mode);
            let mut moved = pts.to_vec();
            moved[k] = nudge(&pts[k]);
            let (t1, _, _) = build_axisym(&moved, model, mode).unwrap();
            for (i, ch) in influenced(&base, &t1, NUDGE).into_iter().enumerate() {
                let is_flagged = flagged[i] == Convergence::Stalled.rank();
                changed_total += usize::from(ch);
                missed_total += usize::from(ch && !is_flagged);
                flagged_total += usize::from(is_flagged);
            }
        }
        assert!(changed_total > 0);
        assert_eq!(missed_total, 0, "{mode:?}: nodes moved by a case without being flagged by it ({changed_total} nodes moved)");
        eprintln!("STATS {mode:?}: moved {changed_total} missed {missed_total} flagged {flagged_total}");
    }

    #[test]
    fn no_node_that_a_case_changes_goes_unflagged_axisymmetric() {
        let m = model(3.0, 0.25);
        let machs = [0.5, 1.0, 1.5, 2.0, 3.0];
        let alphas = [0.0, 2.0, 4.0, 8.0, 12.0, 16.0];
        no_changed_node_is_missed(&matrix(&machs, &alphas, |_, _| true), &m, AlphaMode::Single);
        no_changed_node_is_missed(&matrix(&machs, &alphas, |m, a| (m, a) != (1.5, 4.0)), &m, AlphaMode::Single);
        // Mirror and offset modes: the pairs and the zero-angle case are part of the dependence.
        let both: Vec<f64> = [-8.0, -4.0, 0.0, 4.0, 8.0, 12.0].to_vec();
        no_changed_node_is_missed(&matrix(&[0.5, 1.0, 2.0], &both, |_, a| a != -8.0), &m, AlphaMode::Mirror);
        no_changed_node_is_missed(&matrix(&[0.5, 1.0, 2.0], &both, |_, _| true), &m, AlphaMode::Offset);
    }

    #[test]
    fn the_cell_corners_were_not_enough() {
        // The case that the corner rule missed: the stalled case at (1.0, 8) changes the zero-angle node of its column.
        let m = model(2.5, 0.25);
        let pts = matrix(&MACHS, &ALPHAS, |_, _| true);
        let k = pts.iter().position(|p| (p.mach, p.alpha_deg) == (1.0, 8.0)).unwrap();
        let ranks: Vec<u8> = (0..pts.len()).map(|i| if i == k { Convergence::Stalled.rank() } else { 0 }).collect();
        let status = measure(&pts, &ranks, &m, AlphaMode::Single);
        let (t, _, _) = build_axisym(&pts, &m, AlphaMode::Single).unwrap();
        let na = t.meta.alphas_deg.len();
        let i = t.meta.machs.iter().position(|&x| x == 1.0).unwrap();
        assert_eq!(status[i * na], Convergence::Stalled.rank());
        let flagged = status.iter().filter(|&&r| r > 0).count();
        assert!(flagged > 3 * na, "the case reaches many more nodes than its own: {flagged}");
    }

    #[test]
    fn the_table_builder_and_the_quality_map_agree_on_the_columns() {
        let m = model(2.5, 0.25);
        // Mach 1.0 has no angle above zero (all failed): its column is not usable.
        let pts = matrix(&MACHS, &ALPHAS, |m, a| !(m == 1.0 && a > 0.0));
        let (t, p, usable) = build_axisym(&pts, &m, AlphaMode::Single).unwrap();
        assert_eq!(usable, [0.5, 2.0]);
        let cols = axisym_columns(&p, &usable);
        assert_eq!(cols.iter().map(|c| c.mach).collect::<Vec<_>>(), usable);
        let ranks: Vec<u8> = pts.iter().map(|p| if p.coeffs.is_some() { 1 } else { 0 }).collect();
        let status = measure(&pts, &ranks, &m, AlphaMode::Single);
        let (q, hull) = axisym_map(&t.meta.machs, &t.meta.alphas_deg, &cols, &status);
        assert_eq!(q.len(), t.rows());
        assert_eq!(hull.mach, Some([0.5, 2.0]));
        // The table is built for Mach 1.0 from the neighbours: interpolated, not computed, though a case was run there.
        let (machs, alphas) = (&t.meta.machs, &t.meta.alphas_deg);
        assert_eq!(at(&q, machs, alphas, 1.0, 4.0).origin, Origin::Interpolated);
        assert_eq!(at(&q, machs, alphas, 0.5, 4.0).origin, Origin::Computed);
        assert_eq!(at(&q, machs, alphas, 0.75, 4.0).origin, Origin::Interpolated);
    }

    /// Time of [`dependence`] on the default case matrix (10 Mach numbers x 6 angles) and the default table grid
    /// (Mach 0 to 3 in steps of 0.02, alpha 0 to 90 deg in steps of 1 deg): `cargo test --release -p cfd -- --ignored
    /// dependence_timing --nocapture`.
    #[test]
    #[ignore = "a timing, not a check"]
    fn dependence_timing_on_the_default_matrix() {
        let g = extract(&SampleRocket::default().mesh(), &ExtractOptions::default()).unwrap();
        let m = AeroModel::new(g, AeroOptions { mach_max: 3.0, mach_step: 0.02, alpha_max_deg: 90.0, alpha_step_deg: 1.0, ..Default::default() });
        let machs = [0.3, 0.6, 0.8, 0.95, 1.1, 1.3, 1.6, 2.0, 2.5, 3.0];
        let alphas = [0.0, 2.0, 4.0, 8.0, 12.0, 16.0];
        let pts = matrix(&machs, &alphas, |_, _| true);
        let ranks = vec![Convergence::Converged.rank(); pts.len()];
        let t0 = std::time::Instant::now();
        let (base, _, _) = build_axisym(&pts, &m, AlphaMode::Mirror).unwrap();
        let t_build = t0.elapsed();
        let t1 = std::time::Instant::now();
        let build = |p: &[SolvedPoint]| build_axisym(p, &m, AlphaMode::Mirror).map(|r| r.0);
        let st = dependence(&base, &pts, &ranks, POINT_COMPONENTS, &perturb_point, &build);
        eprintln!(
            "TIMING one build {t_build:.2?}; dependence of {} cases on {} nodes: {:.2?} on {} threads",
            pts.len(),
            base.rows(),
            t1.elapsed(),
            std::thread::available_parallelism().map_or(1, |t| t.get())
        );
        assert!(st.iter().all(|&r| r > 0));
    }

    /// Time of [`dependence`] for a general table: 8 Mach numbers x 5 angles of attack x 3 sideslip angles on the default
    /// general grid (Mach step 0.1 to 3, alpha -180 to 180, beta -90 to 90): `cargo test --release -p cfd -- --ignored
    /// dependence_timing --nocapture`.
    #[test]
    #[ignore = "a timing, not a check"]
    fn dependence_timing_of_a_general_table() {
        let g = extract(&SampleRocket::default().mesh(), &ExtractOptions::default()).unwrap();
        let m = AeroModel::new(g, AeroOptions { mach_max: 3.0, ..Default::default() });
        let machs = [0.3, 0.6, 0.8, 1.1, 1.6, 2.0, 2.5, 3.0];
        let pts = matrix6(&machs, &[0.0, 2.0, 4.0, 8.0, 12.0], &[0.0, 4.0, 8.0], |_, _, _| true);
        let ranks = vec![Convergence::Converged.rank(); pts.len()];
        fn input<'a>(p: &'a [SolvedPoint6], m: &'a AeroModel) -> crate::general::GeneralInput<'a> {
            crate::general::GeneralInput {
                points: p,
                roll: &[],
                model: m,
                flow: FlowModel::Rans,
                source_hash: String::new(),
                extrapolation: Extrapolation::Linear,
                shape: ShapeSymmetry::Axisymmetric,
                average: true,
                offset: false,
                mach_step: 0.1,
                fin_cant_ref_deg: 0.0,
                fin_edges_in_cfd: false,
                base_from_cfd: true,
            }
        }
        // The model table does not depend on the cases: made once, as the CFD stage does.
        let mt = crate::general::model_table(&input(&pts, &m));
        let build = |p: &[SolvedPoint6]| crate::general::build_general_with(&input(p, &m), Some(&mt)).ok().map(|r| r.0);
        let t0 = std::time::Instant::now();
        let base = build(&pts).unwrap();
        let t_build = t0.elapsed();
        let t1 = std::time::Instant::now();
        let st = dependence(&base, &pts, &ranks, POINT6_COMPONENTS, &perturb_point6, &build);
        eprintln!(
            "TIMING one build {t_build:.2?}; dependence of {} cases on {} nodes: {:.2?} on {} threads",
            pts.len(),
            base.rows(),
            t1.elapsed(),
            std::thread::available_parallelism().map_or(1, |t| t.get())
        );
        assert!(st.iter().any(|&r| r > 0));
    }

    /// Two failed cases next to each other in one Mach column, `diverged` and `unknown` (the matrix of the tests of the hole
    /// pass: Mach 0.5 to 3, angles 0 to 16 deg, the failed cases at 8 and 12 deg of Mach 1.5).
    fn adjacent_holes() -> (Vec<SolvedPoint>, Vec<RawCase>, [usize; 2]) {
        let (machs, alphas) = ([0.5, 1.0, 1.5, 2.0, 3.0], [0.0, 2.0, 4.0, 8.0, 12.0, 16.0]);
        let (a, b) = ((1.5, 12.0), (1.5, 8.0));
        let pts = matrix(&machs, &alphas, |m, al| (m, al) != a && (m, al) != b);
        let cases: Vec<RawCase> = pts
            .iter()
            .map(|p| RawCase {
                mach: p.mach,
                alpha_deg: p.alpha_deg,
                beta_deg: 0.0,
                has_result: p.coeffs.is_some(),
                status: match (p.mach, p.alpha_deg) {
                    x if x == a => Convergence::Diverged,
                    x if x == b => Convergence::Unknown,
                    _ => Convergence::Converged,
                },
            })
            .collect();
        let index = |c: (f64, f64)| pts.iter().position(|p| (p.mach, p.alpha_deg) == c).unwrap();
        (pts.clone(), cases, [index(a), index(b)])
    }

    /// The nodes that a failed case moves when it alone is inserted (the other failed cases missing), by an independent
    /// change of the case (the nudge of the checks): the definition of the dependence on a failed case.
    fn nodes_moved_by_the_case_alone(pts: &[SolvedPoint], k: usize, model: &AeroModel) -> Vec<bool> {
        let (bridged, _, _) = build_axisym(pts, model, AlphaMode::Single).unwrap();
        let filled = fill_holes(pts, &bridged, AlphaMode::Single, &euler_parts(model));
        let mut alone = pts.to_vec();
        alone[k] = filled[k];
        let (base, _, _) = build_axisym(&alone, model, AlphaMode::Single).unwrap();
        alone[k] = nudge(&filled[k]);
        let (moved, _, _) = build_axisym(&alone, model, AlphaMode::Single).unwrap();
        influenced(&base, &moved, NUDGE)
    }

    #[test]
    fn a_node_that_rests_on_two_adjacent_failed_cases_reads_the_worse_status_of_the_two() {
        let m = model(3.0, 0.25);
        let (pts, cases, [a, b]) = adjacent_holes();
        let (_, status) = status_axisym(&pts, &cases, &m, AlphaMode::Single);
        let (diverged, unknown) = (Convergence::Diverged.rank(), Convergence::Unknown.rank());
        let (by_a, by_b) = (nodes_moved_by_the_case_alone(&pts, a, &m), nodes_moved_by_the_case_alone(&pts, b, &m));
        assert!(by_a.iter().any(|&x| x) && by_b.iter().any(|&x| x));
        // Every node that the diverged case moves, with the unknown one still missing, reads diverged; every node that the
        // unknown one moves reads at least unknown; and all of them carry the mark.
        let (mut under_a, mut under_b) = (0, 0);
        for (i, &s) in status.iter().enumerate() {
            under_a += usize::from(by_a[i] && rank_of(s) != diverged);
            under_b += usize::from(by_b[i] && rank_of(s) < unknown);
            assert!(!(by_a[i] || by_b[i]) || s & BRIDGED != 0, "node {i} rests on a failed case and has no mark");
        }
        assert_eq!((under_a, under_b), (0, 0), "nodes under-ranked by the diverged case and by the unknown one");
        // Why the table with all the failed cases inserted is not enough alone: where the real table is bridged across
        // the unknown case through the diverged one, the filled table holds the unknown case's value as a knot and the
        // change of the diverged case does not reach the node.
        let (bridged, _, _) = build_axisym(&pts, &m, AlphaMode::Single).unwrap();
        let filled = fill_holes(&pts, &bridged, AlphaMode::Single, &euler_parts(&m));
        let build = |p: &[SolvedPoint]| build_axisym(p, &m, AlphaMode::Single).map(|r| r.0);
        let base = build(&filled).unwrap();
        let ranks: Vec<u8> = cases.iter().map(RawCase::hole_rank).collect();
        let all_filled = dependence(&base, &filled, &ranks, POINT_COMPONENTS, &perturb_point, &build);
        let masked = (0..all_filled.len()).filter(|&i| by_a[i] && all_filled[i] != diverged).count();
        eprintln!(
            "ADJACENT: the diverged case alone moves {} nodes, the unknown one {}; with all inserted {masked} of the diverged case's nodes read lower",
            by_a.iter().filter(|&&x| x).count(),
            by_b.iter().filter(|&&x| x).count()
        );
        assert!(masked > 0, "the setup shows the masking of the table with all the failed cases inserted");
        // The swapped statuses give the mirror image.
        let swapped: Vec<RawCase> = cases
            .iter()
            .map(|c| match c.status {
                Convergence::Diverged => RawCase { status: Convergence::Unknown, ..*c },
                Convergence::Unknown => RawCase { status: Convergence::Diverged, ..*c },
                _ => *c,
            })
            .collect();
        let (_, status) = status_axisym(&pts, &swapped, &m, AlphaMode::Single);
        let under = (0..status.len()).filter(|&i| by_b[i] && rank_of(status[i]) != diverged).count();
        let under_unknown = (0..status.len()).filter(|&i| by_a[i] && rank_of(status[i]) < unknown).count();
        assert_eq!((under, under_unknown), (0, 0));
    }

    #[test]
    fn at_most_the_limit_of_failed_cases_are_inserted_alone_and_the_rest_only_with_all_of_them_inserted() {
        use aero::table::TableMeta;
        use aero::AeroCoeffs;
        use std::sync::atomic::{AtomicUsize, Ordering};
        // One node per failed case; a case that is present (not NaN) moves its node and no other. 40 failed cases, the first
        // 8 of the worst status.
        const N: usize = 40;
        let meta = TableMeta {
            ref_area: 0.01,
            ref_diameter: 0.1,
            length: 1.5,
            machs: (0..N).map(|i| i as f64).collect(),
            alphas_deg: vec![0.0],
            ..Default::default()
        };
        let builds = AtomicUsize::new(0);
        let build = |x: &[f64]| {
            builds.fetch_add(1, Ordering::Relaxed);
            Some(AeroTable::from_fn(meta.clone(), |m, _| AeroCoeffs { cn: 1.0 + 0.5 * x[m as usize].max(0.0), ..Default::default() }))
        };
        let perturb = |p: &f64, _: usize, rel: f64| p + rel;
        let points = vec![f64::NAN; N];
        let filled = vec![0.0; N];
        let ranks: Vec<u8> = (0..N).map(|i| if i < 8 { Convergence::Diverged.rank() } else { Convergence::Unknown.rank() }).collect();
        let st = hole_dependence(N, &points, &filled, &ranks, 1, &perturb, &build);
        for (i, &s) in st.iter().enumerate() {
            assert_eq!(s, ranks[i] | BRIDGED, "node {i}");
        }
        // The table with all inserted: 1 + 10 builds per failed case; each of the limit's cases alone: 1 base + 10 builds.
        assert_eq!(builds.load(Ordering::Relaxed), 1 + 10 * N + SINGLE_INSERT_LIMIT * 11);
        // Few failed cases: all of them alone.
        builds.store(0, Ordering::Relaxed);
        let few: Vec<u8> = (0..N).map(|i| if i < 3 { Convergence::Stalled.rank() } else { 0 }).collect();
        let st = hole_dependence(N, &points, &filled, &few, 1, &perturb, &build);
        assert_eq!(st.iter().filter(|&&r| r > 0).count(), 3);
        assert_eq!(builds.load(Ordering::Relaxed), 1 + 10 * 3 + 3 * 11);
    }

    /// Time of the pass over the failed cases ([`hole_dependence`], with the filling of the cases) on the default case
    /// matrix with three failed cases and the default table grid: `cargo test --release -p cfd -- --ignored
    /// hole_timing --nocapture`.
    #[test]
    #[ignore = "a timing, not a check"]
    fn hole_timing_on_the_default_matrix() {
        let g = extract(&SampleRocket::default().mesh(), &ExtractOptions::default()).unwrap();
        let m = AeroModel::new(g, AeroOptions { mach_max: 3.0, mach_step: 0.02, alpha_max_deg: 90.0, alpha_step_deg: 1.0, ..Default::default() });
        let machs = [0.3, 0.6, 0.8, 0.95, 1.1, 1.3, 1.6, 2.0, 2.5, 3.0];
        let alphas = [0.0, 2.0, 4.0, 8.0, 12.0, 16.0];
        let failed = [(0.95, 4.0), (1.6, 8.0), (2.5, 12.0)];
        let pts = matrix(&machs, &alphas, |mm, a| !failed.contains(&(mm, a)));
        let cases = raw_of(&pts, Convergence::Diverged, |_| Convergence::Converged);
        let (base, _, _) = build_axisym(&pts, &m, AlphaMode::Mirror).unwrap();
        let build = |p: &[SolvedPoint]| build_axisym(p, &m, AlphaMode::Mirror).map(|r| r.0);
        let t0 = std::time::Instant::now();
        let filled = fill_holes(&pts, &base, AlphaMode::Mirror, &euler_parts(&m));
        let t_fill = t0.elapsed();
        let hole_ranks: Vec<u8> = cases.iter().map(RawCase::hole_rank).collect();
        let t1 = std::time::Instant::now();
        let st = hole_dependence(base.rows(), &pts, &filled, &hole_ranks, POINT_COMPONENTS, &perturb_point, &build);
        let t_holes = t1.elapsed();
        let (filled_table, _, _) = build_axisym(&filled, &m, AlphaMode::Mirror).unwrap();
        let change = (0..base.rows()).map(|i| node_change(base.node_values(i), filled_table.node_values(i))).fold(0.0, f64::max);
        let flagged = st.iter().filter(|&&r| r > 0).count();
        eprintln!(
            "TIMING axisymmetric, {} cases, {} failed, {} nodes: filling {t_fill:.2?}, pass over the failed cases {t_holes:.2?} on {} threads ({} builds); {flagged} nodes ({:.1} %) rest on a failed case; filled table against the bridged one: largest change {change:.2e}",
            pts.len(),
            failed.len(),
            base.rows(),
            std::thread::available_parallelism().map_or(1, |t| t.get()),
            1 + failed.len() * (1 + 2 * POINT_COMPONENTS * 10),
            100.0 * flagged as f64 / base.rows() as f64
        );
        // The whole status of the nodes, both passes (the real cases are all converged).
        let t2 = std::time::Instant::now();
        let st = axisym_status(&base, &pts, &cases, AlphaMode::Mirror, &euler_parts(&m), &build);
        eprintln!("TIMING axisym_status (both passes) {:.2?}, {} nodes with a status", t2.elapsed(), st.iter().filter(|&&r| r > 0).count());
        assert!(flagged > 0);
    }

    /// The pass over many failed cases on the default case matrix and grid: 12 failed cases (all inserted alone) and 40
    /// (beyond [`SINGLE_INSERT_LIMIT`]: the 32 of highest status alone, all 40 together):
    /// `cargo test --release -p cfd -- --ignored hole_timing --nocapture`.
    #[test]
    #[ignore = "a timing, not a check"]
    fn hole_timing_with_many_failed_cases() {
        let g = extract(&SampleRocket::default().mesh(), &ExtractOptions::default()).unwrap();
        let m = AeroModel::new(g, AeroOptions { mach_max: 3.0, mach_step: 0.02, alpha_max_deg: 90.0, alpha_step_deg: 1.0, ..Default::default() });
        let machs = [0.3, 0.6, 0.8, 0.95, 1.1, 1.3, 1.6, 2.0, 2.5, 3.0];
        let alphas = [0.0, 2.0, 4.0, 8.0, 12.0, 16.0];
        let candidates: Vec<(f64, f64)> = machs[1..9].iter().flat_map(|&mm| alphas[1..].iter().map(move |&a| (mm, a))).collect();
        for count in [12usize, 40] {
            let failed = &candidates[..count];
            let pts = matrix(&machs, &alphas, |mm, a| !failed.contains(&(mm, a)));
            let (base, _, _) = build_axisym(&pts, &m, AlphaMode::Mirror).unwrap();
            let build = |p: &[SolvedPoint]| build_axisym(p, &m, AlphaMode::Mirror).map(|r| r.0);
            let filled = fill_holes(&pts, &base, AlphaMode::Mirror, &euler_parts(&m));
            let ranks: Vec<u8> = pts.iter().enumerate().map(|(i, p)| if p.coeffs.is_none() { 2 + (i % 5) as u8 } else { 0 }).collect();
            let t0 = std::time::Instant::now();
            let st = hole_dependence(base.rows(), &pts, &filled, &ranks, POINT_COMPONENTS, &perturb_point, &build);
            let singles = count.min(SINGLE_INSERT_LIMIT);
            eprintln!(
                "TIMING many failed cases, axisymmetric, {} nodes, {count} failed: {:.2?} on {} threads ({} builds at most: {singles} alone); {} nodes flagged",
                base.rows(),
                t0.elapsed(),
                std::thread::available_parallelism().map_or(1, |t| t.get()),
                1 + count * POINT_COMPONENTS * 10 + singles * (1 + POINT_COMPONENTS * 10),
                st.iter().filter(|&&r| r > 0).count()
            );
        }
    }

    /// The same for a general table: 8 Mach numbers x 5 angles of attack x 3 sideslip angles, three failed cases, the
    /// default general grid.
    #[test]
    #[ignore = "a timing, not a check"]
    fn hole_timing_of_a_general_table() {
        let g = extract(&SampleRocket::default().mesh(), &ExtractOptions::default()).unwrap();
        let m = AeroModel::new(g, AeroOptions { mach_max: 3.0, ..Default::default() });
        let machs = [0.3, 0.6, 0.8, 1.1, 1.6, 2.0, 2.5, 3.0];
        let failed = [(0.8, 4.0, 4.0), (1.6, 8.0, 0.0), (2.5, 2.0, 8.0)];
        let pts = matrix6(&machs, &[0.0, 2.0, 4.0, 8.0, 12.0], &[0.0, 4.0, 8.0], |mm, a, b| !failed.contains(&(mm, a, b)));
        let cases: Vec<RawCase> = pts
            .iter()
            .map(|p| RawCase {
                mach: p.mach,
                alpha_deg: p.alpha_deg,
                beta_deg: p.beta_deg,
                has_result: p.coeffs.is_some(),
                status: if p.coeffs.is_none() { Convergence::Diverged } else { Convergence::Converged },
            })
            .collect();
        let inp = general_input(&pts, &m, ShapeSymmetry::Axisymmetric, true, false, 0.1);
        let mt = crate::general::model_table(&inp);
        let build = |p: &[SolvedPoint6]| crate::general::build_general_with(&inp.with_points(p), Some(&mt)).ok().map(|r| r.0);
        let (base, _) = crate::general::build_general_with(&inp, Some(&mt)).unwrap();
        let t0 = std::time::Instant::now();
        let filled = fill_holes_general(&inp, &base);
        let t_fill = t0.elapsed();
        let hole_ranks: Vec<u8> = cases.iter().map(RawCase::hole_rank).collect();
        let t1 = std::time::Instant::now();
        let st = hole_dependence(base.rows(), &pts, &filled, &hole_ranks, POINT6_COMPONENTS, &perturb_point6, &build);
        let t_holes = t1.elapsed();
        let filled_table = build(&filled).unwrap();
        let change = (0..base.rows()).map(|i| node_change(base.node_values(i), filled_table.node_values(i))).fold(0.0, f64::max);
        let flagged = st.iter().filter(|&&r| r > 0).count();
        eprintln!(
            "TIMING general, {} cases, {} failed, {} nodes: filling {t_fill:.2?}, pass over the failed cases {t_holes:.2?} on {} threads ({} builds); {flagged} nodes ({:.1} %) rest on a failed case; filled table against the bridged one: largest change {change:.2e}",
            pts.len(),
            failed.len(),
            base.rows(),
            std::thread::available_parallelism().map_or(1, |t| t.get()),
            1 + failed.len() * (1 + 2 * POINT6_COMPONENTS * 10),
            100.0 * flagged as f64 / base.rows() as f64
        );
        assert!(flagged > 0);
    }

    #[test]
    fn a_failed_build_flags_every_node() {
        let m = model(2.5, 0.25);
        let pts = matrix(&MACHS, &ALPHAS, |_, _| true);
        let (base, _, _) = build_axisym(&pts, &m, AlphaMode::Single).unwrap();
        let ranks = vec![Convergence::Unfinished.rank(); pts.len()];
        let st = dependence(&base, &pts, &ranks, POINT_COMPONENTS, &perturb_point, &|_: &[SolvedPoint]| None);
        assert!(st.iter().all(|&r| r == Convergence::Unfinished.rank()));
        // No case with coefficients: nothing to judge.
        let st = dependence(&base, &pts, &vec![0u8; pts.len()], POINT_COMPONENTS, &perturb_point, &|_: &[SolvedPoint]| None);
        assert!(st.iter().all(|&r| r == 0));
    }

    /// Analytic six-component case of a doubly symmetric body.
    fn coeffs6(m: f64, a: f64, b: f64) -> BodyCoeffs6 {
        let (ar, br) = (a.to_radians(), b.to_radians());
        let lat = (ar.sin().powi(2) + br.sin().powi(2)).sqrt();
        let cn = (2.0 + 0.3 * m) * lat;
        let (ey, ez) = if lat > 1e-12 { (br.sin() / lat, ar.sin() / lat) } else { (0.0, 0.0) };
        let (cy, cz) = (-cn * ey, -cn * ez);
        let xcp = 1.0 + 0.05 * m;
        BodyCoeffs6 { cx: -(0.2 + 0.1 * m + 0.002 * (a * a + b * b)), cy, cz, cl: 0.0, cm: xcp * cz / 0.1, cn: -xcp * cy / 0.1 }
    }

    fn matrix6(machs: &[f64], alphas: &[f64], betas: &[f64], has_result: impl Fn(f64, f64, f64) -> bool) -> Vec<SolvedPoint6> {
        let mut v = Vec::new();
        for &m in machs {
            for &a in alphas {
                for &b in betas {
                    v.push(SolvedPoint6 { mach: m, alpha_deg: a, beta_deg: b, coeffs: has_result(m, a, b).then(|| coeffs6(m, a, b)) });
                }
            }
        }
        v
    }

    fn build_general_table(pts: &[SolvedPoint6], model: &AeroModel, shape: ShapeSymmetry, average: bool, offset: bool) -> Option<(AeroTable, Vec<f64>)> {
        build_general_table_step(pts, model, shape, average, offset, 0.25)
    }

    fn general_input<'a>(
        pts: &'a [SolvedPoint6],
        model: &'a AeroModel,
        shape: ShapeSymmetry,
        average: bool,
        offset: bool,
        mach_step: f64,
    ) -> crate::general::GeneralInput<'a> {
        crate::general::GeneralInput {
            points: pts,
            roll: &[],
            model,
            flow: FlowModel::Rans,
            source_hash: "h".into(),
            extrapolation: Extrapolation::Linear,
            shape,
            average,
            offset,
            mach_step,
            fin_cant_ref_deg: 0.0,
            fin_edges_in_cfd: false,
            base_from_cfd: true,
        }
    }

    fn build_general_table_step(
        pts: &[SolvedPoint6],
        model: &AeroModel,
        shape: ShapeSymmetry,
        average: bool,
        offset: bool,
        mach_step: f64,
    ) -> Option<(AeroTable, Vec<f64>)> {
        let inp = general_input(pts, model, shape, average, offset, mach_step);
        let (t, fill) = crate::general::build_general(&inp).map_err(|e| eprintln!("{e:#}")).ok()?;
        Some((t, fill.slopes.iter().map(|s| s.mach).collect()))
    }

    fn nudge6(p: &SolvedPoint6) -> SolvedPoint6 {
        SolvedPoint6 {
            coeffs: p.coeffs.map(|c| BodyCoeffs6 {
                cx: c.cx * 1.05 - 0.01,
                cy: c.cy * 1.05 + 0.01,
                cz: c.cz * 1.05 + 0.01,
                cl: c.cl + 0.01,
                cm: c.cm * 1.12 + 0.01,
                cn: c.cn * 1.12 + 0.01,
            }),
            ..*p
        }
    }

    /// A random error of a six-component case: every component off by its own 0.5 to 15.5 % (the sign random). Returns the
    /// case and the largest relative error.
    fn random_error6(p: &SolvedPoint6, rng: &mut Lcg) -> (SolvedPoint6, f64) {
        let c = p.coeffs.unwrap();
        let e: [f64; 6] = std::array::from_fn(|_| rng.error());
        let d = |v: f64, e: f64| v + e * (1.0 + v.abs());
        let coeffs = BodyCoeffs6 { cx: d(c.cx, e[0]), cy: d(c.cy, e[1]), cz: d(c.cz, e[2]), cl: d(c.cl, e[3]), cm: d(c.cm, e[4]), cn: d(c.cn, e[5]) };
        (SolvedPoint6 { coeffs: Some(coeffs), ..*p }, e.iter().fold(0.0f64, |m, x| m.max(x.abs())))
    }

    /// The general map against two kinds of change of every case: a fixed one (up 5 to 12 %, with an offset) and random
    /// errors of 0.5 to 15.5 % per component. Every node that a change moves by at least the influence threshold of its
    /// size is flagged. Two shapes with their alpha modes: a doubly symmetric one (the mirror images complete the cases and
    /// are averaged) and one without symmetry (the zero-angle values are subtracted).
    #[test]
    fn no_node_that_a_case_changes_goes_unflagged_general() {
        let m = model(2.0, 0.5);
        let machs = [0.5, 1.0, 2.0];
        let mut rng = Lcg(99);
        for (shape, average, offset, alphas, betas) in [
            (ShapeSymmetry::Axisymmetric, true, false, &[0.0, 4.0, 8.0][..], &[0.0, 4.0][..]),
            (ShapeSymmetry::None, true, false, &[-8.0, -4.0, 0.0, 4.0, 8.0][..], &[0.0][..]),
        ] {
            // Without the z mirror symmetry the slope at zero angle needs both signs of the angle of attack.
            let pts = matrix6(&machs, alphas, betas, |m, a, b| (m, a, b) != (1.0, 4.0, 4.0));
            let (base, _) = build_general_table_step(&pts, &m, shape, average, offset, 0.5).unwrap();
            let build = |p: &[SolvedPoint6]| build_general_table_step(p, &m, shape, average, offset, 0.5).map(|r| r.0);
            let (mut moved_total, mut missed, mut trials) = (0usize, 0usize, 0usize);
            for k in (0..pts.len()).filter(|&k| pts[k].coeffs.is_some()) {
                let ranks: Vec<u8> = pts
                    .iter()
                    .enumerate()
                    .map(|(i, p)| {
                        if p.coeffs.is_none() {
                            0
                        } else if i == k {
                            Convergence::Stalled.rank()
                        } else {
                            0
                        }
                    })
                    .collect();
                let flagged = dependence(&base, &pts, &ranks, POINT6_COMPONENTS, &perturb_point6, &build);
                let mut changes = vec![(nudge6(&pts[k]), NUDGE)];
                changes.push(random_error6(&pts[k], &mut rng));
                for (changed, size) in changes {
                    let mut v = pts.clone();
                    v[k] = changed;
                    let (t1, _) = build_general_table_step(&v, &m, shape, average, offset, 0.5).unwrap();
                    let moved = influenced(&base, &t1, size);
                    moved_total += moved.iter().filter(|&&x| x).count();
                    missed += (0..base.rows()).filter(|&i| moved[i] && flagged[i] != Convergence::Stalled.rank()).count();
                    trials += 1;
                }
            }
            eprintln!("STATS {shape:?}: {trials} changes, {moved_total} nodes moved, missed {missed}");
            assert!(moved_total > 0);
            assert_eq!(missed, 0, "{shape:?}: nodes moved by a change of a case without being flagged by it ({moved_total} nodes moved)");
        }
    }

    #[test]
    fn general_map_regions_images_and_extrapolation() {
        // A doubly symmetric shape: cases at alpha 0, 4 and beta 0, 4 at Mach 0.5 and 1.0; the case (1.0, 4, 4) is unfinished.
        let m = model(2.0, 0.5);
        let (machs, alphas, betas) = ([0.5, 1.0], [0.0, 4.0], [0.0, 4.0]);
        let pts = matrix6(&machs, &alphas, &betas, |_, _, _| true);
        let raw: Vec<RawCase> = pts
            .iter()
            .map(|p| RawCase {
                mach: p.mach,
                alpha_deg: p.alpha_deg,
                beta_deg: p.beta_deg,
                has_result: true,
                status: if (p.mach, p.alpha_deg, p.beta_deg) == (1.0, 4.0, 4.0) { Convergence::Unfinished } else { Convergence::Converged },
            })
            .collect();
        let (t, usable) = build_general_table(&pts, &m, ShapeSymmetry::Axisymmetric, true, false).unwrap();
        let cols = general_columns(&raw, &usable, ShapeSymmetry::Axisymmetric);
        assert_eq!(cols.len(), 2);
        let ranks: Vec<u8> = raw.iter().map(RawCase::rank).collect();
        let build = |p: &[SolvedPoint6]| build_general_table(p, &m, ShapeSymmetry::Axisymmetric, true, false).map(|r| r.0);
        let status = dependence(&t, &pts, &ranks, POINT6_COMPONENTS, &perturb_point6, &build);
        let (q, hull) = general_map(&t.meta.machs, &t.meta.alphas_deg, &t.meta.betas_deg, &cols, &status);
        assert_eq!(q.len(), t.rows());
        let (nm, na, nb) = (t.meta.machs.len(), t.meta.alphas_deg.len(), t.meta.betas_deg.len());
        assert_eq!(nm * na * nb, t.rows());
        let n = |mach: f64, a: f64, b: f64| {
            let i = t.meta.machs.iter().position(|&x| (x - mach).abs() < 1e-9).unwrap();
            let j = t.meta.alphas_deg.iter().position(|&x| (x - a).abs() < 1e-9).unwrap();
            let k = t.meta.betas_deg.iter().position(|&x| (x - b).abs() < 1e-9).unwrap();
            q.node((i * na + j) * nb + k).unwrap()
        };
        // The mirror images of the solved points are computed too (the same flow).
        assert_eq!(n(0.5, -4.0, -4.0).origin, Origin::Computed);
        assert_eq!(n(1.0, -4.0, 4.0).origin, Origin::Computed);
        assert_eq!(n(1.0, -4.0, 4.0).convergence, Some(Convergence::Unfinished), "the image of the unfinished case");
        // Outside the rectangle of computed angles: the model fill, anchored at the edge.
        assert_eq!(n(0.5, 8.0, 0.0).origin, Origin::Empirical);
        assert_eq!(n(0.5, 30.0, 30.0).origin, Origin::Empirical);
        // Outside the computed Mach range, the edge column is held.
        assert_eq!(n(0.0, 0.0, 0.0).origin, Origin::Extrapolated);
        assert_eq!(n(2.0, 0.0, 0.0).origin, Origin::Extrapolated);
        assert_eq!(n(0.75, 0.0, 0.0).origin, Origin::Interpolated);
        assert_eq!((hull.mach, hull.alpha_deg, hull.beta_deg), (Some([0.5, 1.0]), Some([-4.0, 4.0]), Some([-4.0, 4.0])));
    }

    // ------------------------------------------------------------ failed cases

    #[test]
    fn a_failed_case_never_reads_converged_for_the_nodes_bridged_over_it() {
        let failed = |status| RawCase { mach: 1.0, alpha_deg: 4.0, beta_deg: 0.0, has_result: false, status };
        // The status of the history it left, at least `unknown`.
        assert_eq!(failed(Convergence::Diverged).hole_rank(), Convergence::Diverged.rank());
        assert_eq!(failed(Convergence::Stalled).hole_rank(), Convergence::Stalled.rank());
        assert_eq!(failed(Convergence::Unknown).hole_rank(), Convergence::Unknown.rank());
        // A case can fail (a cut output file, a startup timeout) after a history that was classified converged.
        assert_eq!(failed(Convergence::Converged).hole_rank(), Convergence::Unknown.rank());
        // A failed run with nothing recorded is `unknown` as well.
        assert_eq!(convergence_of(Status::default()), Convergence::Unknown);
        // A case with coefficients is not a hole, and a hole has no rank as a case.
        let ok = RawCase { has_result: true, ..failed(Convergence::Diverged) };
        assert_eq!((ok.hole_rank(), ok.rank(), failed(Convergence::Diverged).rank()), (0, Convergence::Diverged.rank(), 0));
        // The runner's failed case: the classification of its history is the status.
        let results = vec![outcome(0.5, 4.0, 0.0, None)];
        assert_eq!(raw_cases(&results)[0].hole_rank(), Convergence::Diverged.rank());
    }

    #[test]
    fn the_status_of_the_two_passes_is_joined_by_the_worst_and_the_mark_comes_from_the_holes() {
        let st = join_status(vec![0, 1, 4, 4, 1], vec![0, 0, 6 | BRIDGED, 2 | BRIDGED, 2 | BRIDGED]);
        assert_eq!(st, [0, 1, 6 | BRIDGED, 4 | BRIDGED, 2 | BRIDGED]);
        assert_eq!(rank_of(st[2]), 6);
        // Nothing reaches a node: no status, no mark.
        let one = [SolvedPoint { mach: 1.0, alpha_deg: 1.0, coeffs: None }];
        assert_eq!(hole_dependence(3, &one, &one, &[0], POINT_COMPONENTS, &perturb_point, &|_: &[SolvedPoint]| None), [0, 0, 0]);
    }

    #[test]
    fn a_build_of_the_filled_table_that_fails_flags_every_node_with_the_worst_failed_status() {
        let m = model(2.5, 0.25);
        let pts = matrix(&MACHS, &ALPHAS, |m, a| (m, a) != (2.0, 4.0));
        let filled = fill_holes(&pts, &build_axisym(&pts, &m, AlphaMode::Single).unwrap().0, AlphaMode::Single, &euler_parts(&m));
        let mut ranks = vec![0u8; pts.len()];
        ranks[pts.iter().position(|p| p.coeffs.is_none()).unwrap()] = Convergence::Stalled.rank();
        let st = hole_dependence(7, &pts, &filled, &ranks, POINT_COMPONENTS, &perturb_point, &|_: &[SolvedPoint]| None);
        assert_eq!(st, vec![Convergence::Stalled.rank() | BRIDGED; 7]);
    }

    /// The failed cases of `pts` get the coefficients of the table built without them, and the table built with them is
    /// the table that was built, up to the interpolants having one more node: the largest relative change of a stored value.
    fn filled_table_change(pts: &[SolvedPoint], model: &AeroModel, mode: AlphaMode) -> f64 {
        let (bridged, _, _) = build_axisym(pts, model, mode).unwrap();
        let filled = fill_holes(pts, &bridged, mode, &euler_parts(model));
        assert!(filled.iter().all(|p| p.coeffs.is_some()), "every failed case is given coefficients");
        let (t, _, _) = build_axisym(&filled, model, mode).unwrap();
        (0..bridged.rows()).map(|i| node_change(bridged.node_values(i), t.node_values(i))).fold(0.0, f64::max)
    }

    /// The matrices and holes of the checks of the hole pass: (alpha mode, Mach numbers, angles, a failed case).
    #[allow(clippy::type_complexity)]
    fn hole_matrices() -> Vec<(AlphaMode, Vec<f64>, Vec<f64>, fn(f64, f64) -> bool)> {
        let single: Vec<f64> = vec![0.0, 2.0, 4.0, 8.0, 12.0, 16.0];
        let both: Vec<f64> = vec![-8.0, -4.0, 0.0, 4.0, 8.0, 12.0];
        vec![
            // Single: an inner angle, the highest angle of a column, the zero-angle case.
            (AlphaMode::Single, vec![0.5, 1.0, 1.5, 2.0, 3.0], single.clone(), |m, a| !matches!((m, a), (1.0, 4.0) | (2.0, 16.0) | (0.5, 0.0))),
            // Mirror: a negative angle with its partner solved, a positive angle with its partner solved, a pair that failed
            // together and a zero-angle case.
            (AlphaMode::Mirror, vec![0.5, 1.0, 2.0], both.clone(), |m, a| !matches!((m, a), (1.0, -4.0) | (2.0, 8.0) | (0.5, 4.0) | (0.5, -4.0) | (2.0, 0.0))),
            // Offset: the zero-angle case (whose values are subtracted from every angle), an inner and a negative angle.
            (AlphaMode::Offset, vec![0.5, 1.0, 2.0], both, |m, a| !matches!((m, a), (1.0, 0.0) | (2.0, 4.0) | (0.5, -8.0))),
        ]
    }

    /// The table with a failed case filled differs from the table built without it only by the case being one more node
    /// of the interpolants: a few parts in a thousand for a case inside its column (and none where the alpha mode takes
    /// the value of a partner). A case above the highest solved angle of its column is different: the table continued the
    /// column from the highest solved angle with the Barrowman model, and with the case filled the column ends at the
    /// case, so the continuation above it is anchored at another angle.
    #[test]
    fn the_table_with_a_failed_case_filled_is_the_table_that_was_built_up_to_one_more_node_in_the_interpolants() {
        let m = model(3.0, 0.25);
        for (mode, machs, alphas, ok) in hole_matrices() {
            let holes: Vec<(f64, f64)> = matrix(&machs, &alphas, ok).iter().filter(|p| p.coeffs.is_none()).map(|p| (p.mach, p.alpha_deg)).collect();
            assert!(!holes.is_empty());
            for h in holes {
                let pts = matrix(&machs, &alphas, |mm, a| (mm, a) != h);
                let worst = filled_table_change(&pts, &m, mode);
                let highest = alphas.iter().copied().fold(f64::MIN, f64::max) == h.1;
                eprintln!(
                    "FILLED {mode:?} {h:?}{}: the largest relative change of a stored value against the bridged table {worst:.2e}",
                    if highest { " (highest angle)" } else { "" }
                );
                if !highest {
                    assert!(worst < 1e-2, "{mode:?} {h:?}: {worst}");
                }
            }
        }
    }

    /// Every node that a change of a failed case moves noticeably is flagged with the failed case's status and the mark:
    /// the check of the hole pass. The change differs from the ones the pass makes (another direction and size).
    /// Returns the number of nodes that moved.
    fn no_changed_node_is_missed_by_a_hole(pts: &[SolvedPoint], model: &AeroModel, mode: AlphaMode) -> usize {
        let (bridged, _, _) = build_axisym(pts, model, mode).unwrap();
        let filled = fill_holes(pts, &bridged, mode, &euler_parts(model));
        let build = |p: &[SolvedPoint]| build_axisym(p, model, mode).map(|r| r.0);
        let base = build(&filled).unwrap();
        let want = Convergence::Diverged.rank() | BRIDGED;
        let (mut holes, mut moved_total, mut missed_total, mut flagged_total) = (0, 0, 0, 0);
        for k in (0..pts.len()).filter(|&k| pts[k].coeffs.is_none()) {
            let mut ranks = vec![0u8; pts.len()];
            ranks[k] = Convergence::Diverged.rank();
            let flagged = hole_dependence(base.rows(), pts, &filled, &ranks, POINT_COMPONENTS, &perturb_point, &build);
            let mut moved = filled.clone();
            moved[k] = nudge(&filled[k]);
            let t1 = build(&moved).unwrap();
            for (i, ch) in influenced(&base, &t1, NUDGE).into_iter().enumerate() {
                let is_flagged = flagged[i] == want;
                assert!(flagged[i] == 0 || is_flagged, "a node of a failed case is flagged with its status and the mark: {}", flagged[i]);
                moved_total += usize::from(ch);
                missed_total += usize::from(ch && !is_flagged);
                flagged_total += usize::from(is_flagged);
            }
            holes += 1;
        }
        assert!(holes > 0 && moved_total > 0);
        assert_eq!(missed_total, 0, "{mode:?}: nodes moved by a failed case without being flagged by it ({moved_total} nodes moved)");
        eprintln!("HOLES {mode:?}: {holes} failed cases, moved {moved_total} missed {missed_total} flagged {flagged_total}");
        moved_total
    }

    #[test]
    fn no_node_that_a_failed_case_changes_goes_unflagged_axisymmetric() {
        let m = model(3.0, 0.25);
        for (mode, machs, alphas, ok) in hole_matrices() {
            no_changed_node_is_missed_by_a_hole(&matrix(&machs, &alphas, ok), &m, mode);
        }
    }

    /// The map against random errors of the failed cases of the non-monotone field (the check of
    /// `no_error_of_a_case_reaches_a_node_the_map_misses_axisymmetric` for the cases that failed), over several seeds: no
    /// node that an error moves by twice the threshold of its size is left unflagged, and fewer than 0.5 % of the nodes
    /// moved by the threshold itself (the threshold is a soft line, see [`dependence`]).
    #[test]
    fn no_error_of_a_failed_case_reaches_a_node_the_map_misses_axisymmetric() {
        let g = extract(&SampleRocket::default().mesh(), &ExtractOptions::default()).unwrap();
        let m = AeroModel::new(g, AeroOptions { mach_max: 3.0, mach_step: 0.05, alpha_max_deg: 24.0, alpha_step_deg: 2.0, ..Default::default() });
        let machs = [0.3, 0.6, 0.8, 0.95, 1.1, 1.3, 1.6, 2.0, 2.5, 3.0];
        let alphas = [0.0, 2.0, 4.0, 8.0, 12.0, 16.0];
        let failed = [(0.8, 4.0), (1.1, 8.0), (1.3, 0.0), (1.6, 2.0), (2.0, 16.0), (2.5, 12.0)];
        let pts: Vec<SolvedPoint> = machs
            .iter()
            .flat_map(|&mm| alphas.iter().map(move |&a| (mm, a)))
            .map(|(mm, a)| SolvedPoint { mach: mm, alpha_deg: a, coeffs: (!failed.contains(&(mm, a))).then(|| bump(mm, a)) })
            .collect();
        let (bridged, _, _) = build_axisym(&pts, &m, AlphaMode::Single).unwrap();
        let filled = fill_holes(&pts, &bridged, AlphaMode::Single, &euler_parts(&m));
        let build = |p: &[SolvedPoint]| build_axisym(p, &m, AlphaMode::Single).map(|r| r.0);
        let base = build(&filled).unwrap();
        let seeds = [4242u64, 1, 2, 3, 4];
        let mut rngs: Vec<Lcg> = seeds.iter().map(|&s| Lcg(s)).collect();
        // Per seed: nodes moved by the threshold, left unflagged at the threshold, left unflagged at twice it.
        let mut tally = vec![(0usize, 0usize, 0usize); seeds.len()];
        for k in (0..pts.len()).filter(|&k| pts[k].coeffs.is_none()) {
            let mut ranks = vec![0u8; pts.len()];
            ranks[k] = Convergence::Diverged.rank();
            let flagged = hole_dependence(base.rows(), &pts, &filled, &ranks, POINT_COMPONENTS, &perturb_point, &build);
            for (rng, t) in rngs.iter_mut().zip(tally.iter_mut()) {
                for _ in 0..8 {
                    let mut v = filled.clone();
                    let (changed, size) = random_error(&filled[k], rng);
                    v[k] = changed;
                    let t1 = build(&v).unwrap();
                    let (moved, clearly) = (influenced(&base, &t1, size), influenced(&base, &t1, 2.0 * size));
                    t.0 += moved.iter().filter(|&&x| x).count();
                    t.1 += (0..base.rows()).filter(|&i| moved[i] && flagged[i] == 0).count();
                    t.2 += (0..base.rows()).filter(|&i| clearly[i] && flagged[i] == 0).count();
                }
            }
        }
        eprintln!("ORACLE failed cases, axisymmetric, {} seeds: (moved, unflagged at the threshold, unflagged at twice it) {tally:?}", seeds.len());
        for (seed, t) in seeds.iter().zip(&tally) {
            assert!(t.0 > 0);
            assert_eq!(t.2, 0, "seed {seed}: nodes moved by twice the threshold of an error without being flagged ({} moved)", t.0);
            assert!(t.1 * 200 < t.0, "seed {seed}: {} of {} nodes moved by the threshold are not flagged", t.1, t.0);
        }
    }

    /// The Mach columns of the mid-range checks and the node of the table that is in each of them.
    const MID_MACHS: [f64; 8] = [0.5, 0.8, 1.0, 1.3, 1.6, 2.0, 2.5, 3.0];

    fn flagged_machs(pts: &[SolvedPoint]) -> (Vec<f64>, Vec<(f64, f64, bool)>) {
        let m = model(3.0, 0.1);
        let cases = raw_of(pts, Convergence::Diverged, |_| Convergence::Converged);
        let (t, st) = status_axisym(pts, &cases, &m, AlphaMode::Single);
        let na = t.meta.alphas_deg.len();
        let nodes = t
            .meta
            .machs
            .iter()
            .enumerate()
            .flat_map(|(i, &mm)| t.meta.alphas_deg.iter().enumerate().map(move |(j, &a)| (i, j, mm, a)))
            .map(|(i, j, mm, a)| {
                let s = st[i * na + j];
                assert!(s == 0 || s == Convergence::Converged.rank() || s == (Convergence::Diverged.rank() | BRIDGED), "node status {s}");
                (mm, a, s == Convergence::Diverged.rank() | BRIDGED)
            })
            .collect();
        (t.meta.machs.clone(), nodes)
    }

    #[test]
    fn a_failed_case_in_the_middle_of_the_mach_range_flags_the_nodes_between_its_neighbours_and_not_the_far_columns() {
        // The case (1.3, 4) failed: the Mach columns 1.0 and 1.6 are its neighbours, 0.8 and 2.0 the next ones.
        let alphas = [0.0, 2.0, 4.0, 8.0, 12.0];
        let pts = matrix(&MID_MACHS, &alphas, |m, a| (m, a) != (1.3, 4.0));
        let (_, nodes) = flagged_machs(&pts);
        let flagged = |mach: f64, a: f64| nodes.iter().find(|n| (n.0 - mach).abs() < 1e-9 && (n.1 - a).abs() < 1e-9).unwrap().2;
        // Between the neighbouring columns the nodes at the angle of the failed case, and every angle of its column (the
        // zero-angle slope comes from the lowest positive angles), rest on it.
        for mach in [1.1, 1.2, 1.3, 1.4, 1.5] {
            assert!(flagged(mach, 4.0), "Mach {mach}");
        }
        for a in alphas {
            assert!(flagged(1.3, a), "its own column, alpha {a}");
        }
        // The columns of the neighbours hold their own values, the cubic across Mach reaches one column further, and no
        // node at or beyond the second neighbours rests on it.
        for &(mach, a, f) in &nodes {
            if mach <= 0.8 + 1e-9 || mach >= 2.0 - 1e-9 {
                assert!(!f, "far from the failed case: Mach {mach} alpha {a}");
            }
        }
        assert!(!flagged(1.0, 4.0) && !flagged(1.6, 4.0), "the neighbouring columns hold their own values");
        assert!(nodes.iter().filter(|n| n.2).count() > 20);
    }

    #[test]
    fn a_whole_mach_column_that_failed_is_bridged_by_its_neighbours_and_flags_the_nodes_between_them() {
        let alphas = [0.0, 2.0, 4.0, 8.0, 12.0];
        let pts = matrix(&MID_MACHS, &alphas, |m, _| m != 1.3);
        let (machs, nodes) = flagged_machs(&pts);
        assert!(machs.iter().any(|&m| (m - 1.3).abs() < 1e-9));
        let flagged = |mach: f64, a: f64| nodes.iter().find(|n| (n.0 - mach).abs() < 1e-9 && (n.1 - a).abs() < 1e-9).unwrap().2;
        for mach in [1.1, 1.2, 1.3, 1.4, 1.5] {
            for a in alphas {
                assert!(flagged(mach, a), "Mach {mach} alpha {a}");
            }
        }
        for &(mach, a, f) in &nodes {
            if mach <= 0.8 + 1e-9 || mach >= 2.0 - 1e-9 {
                assert!(!f, "far from the failed column: Mach {mach} alpha {a}");
            }
        }
    }

    #[test]
    fn a_failed_first_or_last_mach_column_still_cannot_be_bridged() {
        let m = model(3.0, 0.25);
        for edge in [0.5, 3.0] {
            let pts = matrix(&MACHS_EDGE, &ALPHAS, |mm, _| mm != edge);
            let e = build_axisym(&pts, &m, AlphaMode::Single);
            assert!(e.is_none(), "Mach {edge}");
            let e = crate::table::build_from_points(&pts, &m, FlowModel::Euler, "h".into(), Extrapolation::Linear).unwrap_err().to_string();
            assert!(e.starts_with("[IY-F004] "), "{e}");
        }
    }

    const MACHS_EDGE: [f64; 4] = [0.5, 1.0, 2.0, 3.0];

    /// The cases of the general checks and a hole in each: (shape, average, offset, angles of attack, sideslip angles, the
    /// failed cases).
    #[allow(clippy::type_complexity)]
    fn general_hole_matrices() -> Vec<(ShapeSymmetry, bool, bool, Vec<f64>, Vec<f64>, fn(f64, f64, f64) -> bool)> {
        vec![
            // A doubly symmetric shape: the images complete the cases; a case in the interior, one at the edge of the solved
            // rectangle and the zero-angle case fail.
            (ShapeSymmetry::Axisymmetric, true, false, vec![0.0, 4.0, 8.0], vec![0.0, 4.0], |m, a, b| {
                !matches!((m, a, b), (1.0, 4.0, 4.0) | (0.5, 8.0, 0.0) | (2.0, 0.0, 0.0))
            }),
            // A pitch-plane shape (mirror symmetric in sideslip only), offset mode.
            (ShapeSymmetry::PitchPlane, false, true, vec![-8.0, -4.0, 0.0, 4.0, 8.0], vec![0.0, 4.0], |m, a, b| {
                !matches!((m, a, b), (1.0, -4.0, 0.0) | (2.0, 4.0, 4.0))
            }),
            // No symmetry: the zero-angle values are subtracted from every case.
            (ShapeSymmetry::None, true, false, vec![-8.0, -4.0, 0.0, 4.0, 8.0], vec![0.0], |m, a, b| !matches!((m, a, b), (1.0, 4.0, 0.0) | (0.5, 0.0, 0.0))),
        ]
    }

    #[test]
    fn no_node_that_a_failed_case_changes_goes_unflagged_general() {
        let m = model(2.0, 0.5);
        let machs = [0.5, 1.0, 2.0];
        let mut rng = Lcg(31337);
        for (shape, average, offset, alphas, betas, ok) in general_hole_matrices() {
            let pts = matrix6(&machs, &alphas, &betas, ok);
            let inp = general_input(&pts, &m, shape, average, offset, 0.5);
            let (bridged, _) = crate::general::build_general(&inp).unwrap();
            let filled = fill_holes_general(&inp, &bridged);
            assert!(filled.iter().all(|p| p.coeffs.is_some()), "{shape:?}: every failed case is given coefficients");
            let build = |p: &[SolvedPoint6]| build_general_table_step(p, &m, shape, average, offset, 0.5).map(|r| r.0);
            let base = build(&filled).unwrap();
            let want = Convergence::Diverged.rank() | BRIDGED;
            let (mut holes, mut moved_total, mut missed, mut flagged_total) = (0, 0, 0, 0);
            for k in (0..pts.len()).filter(|&k| pts[k].coeffs.is_none()) {
                let mut ranks = vec![0u8; pts.len()];
                ranks[k] = Convergence::Diverged.rank();
                let flagged = hole_dependence(base.rows(), &pts, &filled, &ranks, POINT6_COMPONENTS, &perturb_point6, &build);
                for (changed, size) in [(nudge6(&filled[k]), NUDGE), random_error6(&filled[k], &mut rng)] {
                    let mut v = filled.clone();
                    v[k] = changed;
                    let t1 = build(&v).unwrap();
                    let moved = influenced(&base, &t1, size);
                    moved_total += moved.iter().filter(|&&x| x).count();
                    missed += (0..base.rows()).filter(|&i| moved[i] && flagged[i] != want).count();
                }
                flagged_total += flagged.iter().filter(|&&r| r == want).count();
                assert!(flagged.iter().all(|&r| r == 0 || r == want));
                holes += 1;
            }
            eprintln!("HOLES {shape:?}: {holes} failed cases, {moved_total} nodes moved, missed {missed}, flagged {flagged_total}");
            assert!(holes > 0 && moved_total > 0, "{shape:?}");
            assert_eq!(missed, 0, "{shape:?}: nodes moved by a failed case without being flagged by it ({moved_total} nodes moved)");
        }
    }

    /// [`the_table_with_a_failed_case_filled_is_the_table_that_was_built_up_to_one_more_node_in_the_interpolants`] for the
    /// general builder: one failed case at a time, the largest relative change of a stored value.
    #[test]
    fn the_general_table_with_a_failed_case_filled_is_the_table_that_was_built() {
        let m = model(2.0, 0.5);
        let machs = [0.5, 1.0, 2.0];
        for (shape, average, offset, alphas, betas, ok) in general_hole_matrices() {
            let holes: Vec<(f64, f64, f64)> =
                matrix6(&machs, &alphas, &betas, ok).iter().filter(|p| p.coeffs.is_none()).map(|p| (p.mach, p.alpha_deg, p.beta_deg)).collect();
            for h in holes {
                let pts = matrix6(&machs, &alphas, &betas, |mm, a, b| (mm, a, b) != h);
                let inp = general_input(&pts, &m, shape, average, offset, 0.5);
                let (bridged, _) = crate::general::build_general(&inp).unwrap();
                let filled = fill_holes_general(&inp, &bridged);
                let (t, _) = build_general_table_step(&filled, &m, shape, average, offset, 0.5).unwrap();
                let worst = (0..bridged.rows()).map(|i| node_change(bridged.node_values(i), t.node_values(i))).fold(0.0, f64::max);
                let top = alphas.iter().copied().fold(f64::MIN, f64::max) == h.1 || betas.iter().copied().fold(f64::MIN, f64::max) == h.2 && h.2 > 0.0;
                eprintln!("FILLED {shape:?} {h:?}{}: {worst:.2e}", if top { " (edge of the solved region)" } else { "" });
                if !top {
                    assert!(worst < 5e-2, "{shape:?} {h:?}: {worst}");
                }
            }
        }
    }

    #[test]
    fn a_failed_first_or_last_mach_column_cannot_be_bridged_general() {
        let m = model(3.0, 0.5);
        for edge in [0.5, 3.0] {
            let pts = matrix6(&[0.5, 1.0, 2.0, 3.0], &[0.0, 4.0, 8.0], &[0.0, 4.0], |mm, _, _| mm != edge);
            let inp = general_input(&pts, &m, ShapeSymmetry::Axisymmetric, true, false, 0.5);
            let e = crate::general::build_general(&inp).unwrap_err().to_string();
            assert!(e.starts_with("[IY-F004] "), "{e}");
        }
    }

    #[test]
    fn a_general_table_gives_the_nodes_that_rest_on_a_failed_case_its_status_and_the_mark() {
        let m = model(3.0, 0.25);
        let machs = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0];
        let pts = matrix6(&machs, &[0.0, 4.0, 8.0], &[0.0, 4.0], |mm, a, b| (mm, a, b) != (1.5, 4.0, 4.0));
        let cases: Vec<RawCase> = pts
            .iter()
            .map(|p| RawCase {
                mach: p.mach,
                alpha_deg: p.alpha_deg,
                beta_deg: p.beta_deg,
                has_result: p.coeffs.is_some(),
                status: if p.coeffs.is_none() { Convergence::Diverged } else { Convergence::Converged },
            })
            .collect();
        let inp = general_input(&pts, &m, ShapeSymmetry::Axisymmetric, true, false, 0.25);
        let (t, fill) = crate::general::build_general(&inp).unwrap();
        let build = |p: &[SolvedPoint6]| build_general_table_step(p, &m, ShapeSymmetry::Axisymmetric, true, false, 0.25).map(|r| r.0);
        let st = general_status(&t, &inp, &cases, &build);
        assert_eq!(st.len(), t.rows());
        let usable: Vec<f64> = fill.slopes.iter().map(|s| s.mach).collect();
        let cols = general_columns(&cases, &usable, ShapeSymmetry::Axisymmetric);
        let (q, _) = general_map(&t.meta.machs, &t.meta.alphas_deg, &t.meta.betas_deg, &cols, &st);
        let (na, nb) = (t.meta.alphas_deg.len(), t.meta.betas_deg.len());
        let at = |mach: f64, a: f64, b: f64| {
            let i = t.meta.machs.iter().position(|&x| (x - mach).abs() < 1e-9).unwrap();
            let j = t.meta.alphas_deg.iter().position(|&x| (x - a).abs() < 1e-9).unwrap();
            let k = t.meta.betas_deg.iter().position(|&x| (x - b).abs() < 1e-9).unwrap();
            q.node((i * na + j) * nb + k).unwrap()
        };
        let diverged = Some(Convergence::Diverged);
        assert_eq!(at(1.5, 4.0, 4.0), NodeQuality::new(Origin::Interpolated, diverged).with_bridged(true));
        for mach in [1.25, 1.75] {
            let n = at(mach, 4.0, 4.0);
            assert!(n.bridged && n.convergence == diverged, "Mach {mach}: {n:?}");
        }
        // The neighbouring columns hold their own values, and the second neighbours and beyond do not feel the failed case.
        for mach in [0.5, 1.0, 2.0, 2.5, 3.0] {
            assert!(!at(mach, 4.0, 4.0).bridged, "Mach {mach}");
        }
        assert_eq!(at(0.5, 4.0, 4.0), NodeQuality::new(Origin::Computed, Some(Convergence::Converged)));
        assert!(q.bridged_count() > 0 && q.bridged_count() < q.len());
    }

    fn outcome(mach: f64, alpha: f64, roll_hat: f64, status: Option<Status>) -> crate::runner::CaseOutcome {
        use crate::case::{CaseResult, CaseSpec};
        use crate::convergence::Classification;
        let result = status.map(|s| {
            let mut r: CaseResult = serde_json::from_value(serde_json::json!({
                "input_hash": "h", "mach": mach, "alpha_deg": alpha, "coeffs": {"cn": 0.1, "ca": 0.3, "mom": 0.1},
                "iterations": 100, "converged": true, "residual_first": -1.0, "residual_last": -8.0, "wall_seconds": 1.0
            }))
            .unwrap();
            r.convergence = Classification { status: s, ..Default::default() };
            r
        });
        let assessment = Classification { status: Status::Diverged, ..Default::default() };
        crate::runner::CaseOutcome {
            spec: CaseSpec { mach, alpha_deg: alpha, beta_deg: 0.0, roll_hat },
            result,
            error: None,
            cached: false,
            warm: false,
            assessment,
        }
    }

    #[test]
    fn raw_cases_take_the_status_of_the_result_or_of_the_failed_run_and_leave_out_the_roll_pairs() {
        let results = vec![
            outcome(0.5, 0.0, 0.0, Some(Status::Converged)),
            outcome(0.5, 4.0, 0.0, Some(Status::LimitCycle)),
            outcome(0.5, 8.0, 0.0, None),
            outcome(0.5, 0.0, 0.01, Some(Status::Converged)),
        ];
        let raw = raw_cases(&results);
        assert_eq!(raw.len(), 3, "the roll case is not a case of the table");
        assert_eq!((raw[0].has_result, raw[0].status), (true, Convergence::Converged));
        assert_eq!((raw[1].has_result, raw[1].status), (true, Convergence::LimitCycle));
        assert_eq!((raw[2].has_result, raw[2].status), (false, Convergence::Diverged), "a failed case carries the classification of the history it left");
        assert_eq!(raw.iter().map(RawCase::rank).collect::<Vec<_>>(), [1, 5, 0], "a case without coefficients cannot change a node");
        let counts = run_case_counts(&results);
        assert_eq!((counts.total, counts.failed, counts.converged, counts.limit_cycle, counts.diverged), (4, 1, 2, 1, 1));
    }

    /// A RANS case with coefficients as the runner leaves it: the classification `class` and the acceptance flags of
    /// `done.json` (with the reference peak of its verdict).
    fn kept(class: Status, converged: bool, limit_cycle: bool, stalled: bool) -> crate::runner::CaseOutcome {
        let mut o = outcome(2.375, 4.0, 0.0, Some(class));
        let r = o.result.as_mut().unwrap();
        (r.converged, r.limit_cycle, r.stalled) = (converged, limit_cycle, stalled);
        r.reference_peak = Some(crate::case::ResidualPeak { rho: -1.0, nu: -4.0 });
        o
    }

    /// An Euler case with coefficients: no RANS verdict; `converged = false` is a case kept without reaching the residual
    /// target (practically converged, `accepted` in `cfd_cases.csv`).
    fn euler(class: Status, converged: bool) -> crate::runner::CaseOutcome {
        let mut o = outcome(2.375, 4.0, 0.0, Some(class));
        o.result.as_mut().unwrap().converged = converged;
        o
    }

    #[test]
    fn a_case_the_runner_did_not_accept_as_converged_is_not_converged_for_its_nodes_whatever_its_class() {
        // Class converged, accepted with a stalled residual (rans_verdict = stalled, status = unconverged): stalled.
        assert_eq!(case_status(&kept(Status::Converged, false, true, true)), Convergence::Stalled);
        // Class converged, accepted as a limit cycle: limit_cycle.
        assert_eq!(case_status(&kept(Status::Converged, false, true, false)), Convergence::LimitCycle);
        // Class converged, kept without meeting the acceptance rule (rans_verdict = not_converged, status = accepted): unfinished.
        assert_eq!(case_status(&kept(Status::Converged, false, false, false)), Convergence::Unfinished);
        // Converged by both: converged.
        assert_eq!(case_status(&kept(Status::Converged, true, false, false)), Convergence::Converged);
        // An Euler case has no verdict: the classification of its history decides. Kept as practically converged
        // (status = accepted) with a history classified converged, it is converged; kept with a history classified unfinished,
        // it is unfinished.
        assert_eq!(crate::runner::csv_status(euler(Status::Converged, false).result.as_ref()), "accepted");
        assert_eq!(crate::runner::rans_verdict_name(euler(Status::Converged, false).result.as_ref()), "");
        assert_eq!(case_status(&euler(Status::Converged, false)), Convergence::Converged);
        assert_eq!(case_status(&euler(Status::Converged, true)), Convergence::Converged);
        assert_eq!(case_status(&euler(Status::Unfinished, false)), Convergence::Unfinished);
        assert_eq!(case_status(&euler(Status::LimitCycle, false)), Convergence::LimitCycle);
        // A class worse than the acceptance stays.
        assert_eq!(case_status(&kept(Status::LimitCycle, false, true, true)), Convergence::LimitCycle);
        assert_eq!(case_status(&kept(Status::Stalled, false, false, false)), Convergence::Stalled);
        assert_eq!(case_status(&kept(Status::Diverged, false, true, false)), Convergence::Diverged);
        // The worse of the two: a class unfinished with a stalled verdict is stalled, a kept case stored without a
        // classification (`unknown`) is unfinished.
        assert_eq!(case_status(&kept(Status::Unfinished, false, true, true)), Convergence::Stalled);
        assert_eq!(case_status(&kept(Status::Unknown, false, false, false)), Convergence::Unfinished);
        // A failed case keeps the classification of the history it left and the rank it gives the nodes bridged over it.
        let failed = outcome(2.375, 4.0, 0.0, None);
        assert_eq!(case_status(&failed), Convergence::Diverged);
        let raw = raw_cases(&[failed, kept(Status::Converged, true, false, false)]);
        assert_eq!((raw[0].status, raw[0].hole_rank(), raw[0].rank()), (Convergence::Diverged, Convergence::Diverged.rank(), 0));
        let unknown = crate::runner::CaseOutcome { assessment: Default::default(), ..outcome(2.375, 4.0, 0.0, None) };
        assert_eq!(raw_cases(&[unknown])[0].hole_rank(), Convergence::Unknown.rank());
    }

    #[test]
    fn a_stored_result_without_a_classification_takes_its_rans_verdict_or_unknown() {
        // done.json as v0.4.0 wrote it for RANS: the verdict (reference_peak, limit_cycle, stalled, residual_drop) and no
        // convergence record. Reused, it has no classification (`unknown`).
        let done = |converged: bool, stalled: bool| -> crate::case::CaseResult {
            let mut j = serde_json::json!({
                "input_hash": "0123456789abcdef", "mach": 2.375, "alpha_deg": -4.0, "coeffs": {"cn": -0.66, "ca": 0.24, "mom": -0.14},
                "beta_deg": 0.0, "roll_hat": 0.0, "iterations": 2400, "converged": converged, "residual_first": -3.6, "residual_last": -6.1,
                "wall_seconds": 812.4, "reference_peak": {"rho": -2.4, "nu": -6.9}, "yplus_p95": 0.52,
                "axial": {"wall_cfx": 0.21, "base_cfx": 0.09, "base_in_cfx": false, "markers_missing": false}
            });
            if stalled {
                j["limit_cycle"] = true.into();
                j["stalled"] = true.into();
                j["residual_drop"] = 0.8.into();
                j["warnings"] = serde_json::json!(["[IY-F520] unconverged: stalled residual; coefficients averaged over the last 400 iterations"]);
            }
            serde_json::from_value(j).unwrap()
        };
        let reused = |r: crate::case::CaseResult| crate::runner::CaseOutcome {
            spec: crate::case::CaseSpec::new(r.mach, r.alpha_deg),
            result: Some(r),
            error: None,
            cached: true,
            warm: false,
            assessment: Default::default(),
        };
        let stalled = reused(done(false, true));
        assert!(stalled.convergence().is_blank() && stalled.convergence().status == Status::Unknown);
        assert_eq!(crate::runner::rans_verdict_name(stalled.result.as_ref()), "stalled");
        // The stalled verdict is worse than an unknown classification: the case is stalled for its nodes, not merely unknown.
        assert_eq!(case_status(&stalled), Convergence::Stalled);
        // A converged verdict does not make an unclassified case converged: it stays unknown (IY-O552, not IY-O034).
        let converged = reused(done(true, false));
        assert_eq!(crate::runner::rans_verdict_name(converged.result.as_ref()), "converged");
        assert_eq!(case_status(&converged), Convergence::Unknown);
        let c = run_case_counts(&[stalled, converged]);
        assert_eq!((c.total, c.stalled, c.unknown, c.unconverged()), (2, 1, 1, 1));
    }

    #[test]
    fn a_rans_case_is_unconverged_for_its_nodes_exactly_when_its_verdict_is_not_converged_and_an_euler_case_by_its_class() {
        // Every classification with every set of acceptance flags the runner writes (converged; kept; a limit cycle; a stalled
        // residual, which is averaged like a limit cycle). The runner counts a case converged only with a `converged`
        // classification.
        for class in Status::ALL {
            for (converged, limit_cycle, stalled) in [(true, false, false), (false, false, false), (false, true, false), (false, true, true)] {
                if converged && class != Status::Converged {
                    continue;
                }
                let o = kept(class, converged, limit_cycle, stalled);
                let s = case_status(&o);
                assert!(s.rank() >= convergence_of(class).rank(), "{class:?} {converged} {limit_cycle} {stalled}: {s:?}");
                assert_eq!(s.is_unconverged(), !converged, "{class:?} {converged} {limit_cycle} {stalled}: {s:?}");
                assert_eq!(crate::runner::csv_status(o.result.as_ref()) == "converged", converged);
                assert_eq!(crate::runner::rans_verdict_name(o.result.as_ref()) == "converged", converged);
                let c = run_case_counts(std::slice::from_ref(&o));
                assert_eq!((c.total, c.get(s), c.unconverged()), (1, 1, usize::from(s.is_unconverged())));
            }
        }
        // Euler (no verdict; the runner keeps no limit cycle or stalled residual): the status is the classification, converged
        // by the runner or not.
        for class in Status::ALL {
            for converged in [true, false] {
                if converged && class != Status::Converged {
                    continue;
                }
                let o = euler(class, converged);
                assert_eq!(case_status(&o), convergence_of(class), "{class:?} {converged}");
                let c = run_case_counts(std::slice::from_ref(&o));
                assert_eq!(c.get(convergence_of(class)), 1);
            }
        }
    }

    #[test]
    fn case_counts_follow_the_statuses() {
        let c = case_counts([(false, Convergence::Converged), (false, Convergence::Stalled), (true, Convergence::Unknown), (true, Convergence::Diverged)]);
        assert_eq!((c.total, c.failed, c.converged, c.stalled, c.unknown, c.diverged, c.unconverged()), (4, 2, 1, 1, 1, 1, 2));
    }
}
