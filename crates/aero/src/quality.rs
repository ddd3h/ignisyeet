// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Provenance and per-node quality of an aerodynamic table (sidecar fields, table format 5).
//!
//! The coefficient columns of a table say nothing about how the numbers were made. The JSON sidecar
//! therefore optionally carries three records, all with `#[serde(default)]` so that older sidecars load
//! with the records absent and older readers ignore them:
//!
//! * [`Provenance`]: the method, the program version and commit, the cache key, and for a CFD table the
//!   solver, the flow model, the mesh and the number of cases per convergence status;
//! * [`ComputedHull`]: the Mach, angle-of-attack and sideslip ranges that CFD cases cover;
//! * [`QualityMap`]: the origin of every node of the table grid ([`Origin`]) and, for nodes that depend on CFD
//!   cases, the worst convergence status ([`Convergence`]) of the cases they depend on. A node that depends on a case
//!   that failed (no coefficients; the table bridges it from the cases around it) is marked `bridged`, and its status
//!   includes the status of the failed case.
//!
//! A table without a quality map (an external table, a table written by an older version) has unknown quality:
//! nothing is assumed about it.
//!
//! # Encoding of the quality map
//!
//! The nodes are taken in the row order of the table CSV (Mach outermost, then alpha, then beta for a general
//! table). The map lists the distinct node states once (`states`, each `{"origin": ..., "convergence": ...,
//! "bridged": true}`, `convergence` absent for nodes without a CFD case behind them, `bridged` absent for nodes that
//! do not rest on a failed case) and the nodes as runs `[state, count]`: the next `count` nodes have the state
//! `states[state]`. The runs add up to the number of grid nodes.

use serde::{Deserialize, Deserializer, Serialize};
use std::sync::Arc;

/// Where the coefficients of a table node come from.
///
/// The variants are ordered by increasing doubt: [`Origin::rank`] is their position.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Origin {
    /// A component model (Barrowman build-up, panel method): there is no case behind the node.
    Model,
    /// A CFD case at exactly this node.
    Computed,
    /// Between computed nodes (the table grid is finer than the case matrix).
    Interpolated,
    /// Filled from the empirical model: beyond the highest computed angle the CFD value is carried on
    /// with the shape of the Barrowman model.
    Empirical,
    /// Outside the computed Mach range: the value of the edge column is held.
    Extrapolated,
}

impl Origin {
    pub const ALL: [Origin; 5] = [Origin::Model, Origin::Computed, Origin::Interpolated, Origin::Empirical, Origin::Extrapolated];

    /// Position in [`Origin::ALL`] (increasing doubt).
    pub fn rank(self) -> u8 {
        self as u8
    }

    pub fn from_rank(r: u8) -> Option<Origin> {
        Self::ALL.get(r as usize).copied()
    }

    /// The name used in files and messages.
    pub fn name(self) -> &'static str {
        match self {
            Origin::Model => "model",
            Origin::Computed => "computed",
            Origin::Interpolated => "interpolated",
            Origin::Empirical => "empirical",
            Origin::Extrapolated => "extrapolated",
        }
    }
}

/// Convergence status of a CFD case, as classified by the CFD stage.
///
/// The names are those of the classification in `cfd_cases.csv`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Convergence {
    Converged,
    Unfinished,
    Stalled,
    LimitCycle,
    Diverged,
    Unknown,
}

impl Convergence {
    /// In the order of reports and counts.
    pub const ALL: [Convergence; 6] =
        [Convergence::Converged, Convergence::Unfinished, Convergence::Stalled, Convergence::LimitCycle, Convergence::Diverged, Convergence::Unknown];

    /// Rank by increasing doubt, 1-based (0 stands for "no case behind the node"): converged, unknown, unfinished,
    /// stalled, limit cycle, diverged. A node that depends on several cases takes the highest rank.
    pub fn rank(self) -> u8 {
        match self {
            Convergence::Converged => 1,
            Convergence::Unknown => 2,
            Convergence::Unfinished => 3,
            Convergence::Stalled => 4,
            Convergence::LimitCycle => 5,
            Convergence::Diverged => 6,
        }
    }

    pub fn from_rank(r: u8) -> Option<Convergence> {
        Self::ALL.iter().copied().find(|c| c.rank() == r)
    }

    pub fn name(self) -> &'static str {
        match self {
            Convergence::Converged => "converged",
            Convergence::Unfinished => "unfinished",
            Convergence::Stalled => "stalled",
            Convergence::LimitCycle => "limit_cycle",
            Convergence::Diverged => "diverged",
            Convergence::Unknown => "unknown",
        }
    }

    /// The case is known not to be converged (`unfinished`, `stalled`, `limit_cycle`, `diverged`); `unknown` is not.
    pub fn is_unconverged(self) -> bool {
        self.rank() >= Convergence::Unfinished.rank()
    }

    /// The worse of two statuses.
    pub fn worst(a: Convergence, b: Convergence) -> Convergence {
        if b.rank() > a.rank() {
            b
        } else {
            a
        }
    }
}

/// A finding about the quality of the nodes a flight used counts only where the aerodynamics matter: where the largest
/// dynamic pressure of the lookups that used such nodes reached at least this fraction of the largest dynamic pressure
/// of the run's lookups.
///
/// The aerodynamic force is proportional to the dynamic pressure `q = rho v^2 / 2`. A flight starts from rest and a
/// descent under a parachute is slow: there `q` is far below its maximum, the aerodynamics hardly affect the trajectory,
/// and a poor coefficient there changes nothing that matters. 5 % of the maximum is the line below which the force is
/// negligible against the largest one; a coefficient held at the Mach 0.3 value (q of about 4 % of the maximum on the
/// sample flight) does not warn, one used near the maximum does. For a dispersion study the maxima are those over all runs.
pub const Q_SIGNIFICANCE: f64 = 0.05;

/// A table node depends on a CFD case only when the case changes the node noticeably: when a relative error of the case
/// changes the node's values by at least this fraction of it. The coefficients of a case can each be off in their own
/// direction, so the influence of a case on a node adds up the influences of its coefficients (the worst case). A node's
/// error is its influence times the case's error, so a case that is wrong by 10 % (an unconverged case) moves a node of
/// influence 0.01 by 0.1 %, which is the iterative error that a converged case has anyway; below that the case does not
/// matter for the node. The status of a node is the worst status among the cases it depends on in this sense.
pub const INFLUENCE_THRESHOLD: f64 = 0.01;

/// Origin and convergence status of one table node.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct NodeQuality {
    pub origin: Origin,
    /// Worst status of the CFD cases the node depends on; `None` when no case is behind the node.
    pub convergence: Option<Convergence>,
    /// The node rests on a case that failed (it left no coefficients and the table bridges it from the cases around it):
    /// changing the value of that case would change the node. `convergence` then includes the status of the failed case.
    pub bridged: bool,
}

impl NodeQuality {
    pub fn new(origin: Origin, convergence: Option<Convergence>) -> Self {
        Self { origin, convergence, bridged: false }
    }

    /// The same node, marked as resting (or not) on a failed case.
    pub fn with_bridged(self, bridged: bool) -> Self {
        Self { bridged, ..self }
    }

    /// One byte: the origin rank in the low three bits, the convergence rank (0: none) in the next three, and
    /// [`BRIDGED_BIT`].
    pub fn code(self) -> u8 {
        self.origin.rank() | (self.convergence.map_or(0, Convergence::rank) << 3) | if self.bridged { BRIDGED_BIT } else { 0 }
    }

    pub fn from_code(code: u8) -> Option<NodeQuality> {
        if code >= BRIDGED_BIT << 1 {
            return None;
        }
        let origin = Origin::from_rank(code & 7)?;
        let c = code_status_rank(code);
        let convergence = if c == 0 { None } else { Some(Convergence::from_rank(c)?) };
        Some(NodeQuality { origin, convergence, bridged: code_bridged(code) })
    }
}

/// The bit of a node code that marks a node resting on a failed case (see [`NodeQuality::bridged`]).
pub const BRIDGED_BIT: u8 = 1 << 6;

/// Origin rank (low three bits) of a node code.
pub fn code_origin_rank(code: u8) -> u8 {
    code & 7
}

/// Convergence rank (0: none) of a node code.
pub fn code_status_rank(code: u8) -> u8 {
    (code >> 3) & 7
}

/// Whether a node code marks a node that rests on a failed case.
pub fn code_bridged(code: u8) -> bool {
    code & BRIDGED_BIT != 0
}

/// The origin of every table node, run-length encoded in the sidecar (see the module documentation).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct QualityMap {
    codes: Arc<Vec<u8>>,
    /// Why a quality map read from a sidecar was not usable (it is then empty).
    problem: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct StateRepr {
    origin: Origin,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    convergence: Option<Convergence>,
    /// The node rests on a failed case; absent when it does not.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    bridged: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct QualityRepr {
    states: Vec<StateRepr>,
    runs: Vec<(usize, u64)>,
}

impl QualityMap {
    /// A map from the node codes ([`NodeQuality::code`]) in grid order.
    pub fn from_codes(codes: Vec<u8>) -> Self {
        Self { codes: Arc::new(codes), problem: None }
    }

    /// `n` nodes of one origin.
    pub fn uniform(origin: Origin, n: usize) -> Self {
        Self::from_codes(vec![NodeQuality::new(origin, None).code(); n])
    }

    pub fn from_nodes(nodes: impl IntoIterator<Item = NodeQuality>) -> Self {
        Self::from_codes(nodes.into_iter().map(NodeQuality::code).collect())
    }

    pub fn len(&self) -> usize {
        self.codes.len()
    }

    pub fn is_empty(&self) -> bool {
        self.codes.is_empty()
    }

    /// Node codes in grid order.
    pub fn codes(&self) -> &[u8] {
        &self.codes
    }

    /// The quality of node `i` (grid order).
    pub fn node(&self, i: usize) -> Option<NodeQuality> {
        self.codes.get(i).and_then(|&c| NodeQuality::from_code(c))
    }

    /// Why the map read from a sidecar cannot be used (None for a usable map).
    pub fn problem(&self) -> Option<&str> {
        self.problem.as_deref()
    }

    fn invalid(why: impl Into<String>) -> Self {
        Self { codes: Arc::new(Vec::new()), problem: Some(why.into()) }
    }

    /// Number of nodes that rest on a failed case.
    pub fn bridged_count(&self) -> usize {
        self.codes.iter().filter(|&&c| code_bridged(c)).count()
    }

    /// Number of nodes per state, in order of first appearance.
    pub fn counts(&self) -> Vec<(NodeQuality, u64)> {
        let mut out: Vec<(NodeQuality, u64)> = Vec::new();
        for &c in self.codes.iter() {
            let Some(n) = NodeQuality::from_code(c) else { continue };
            match out.iter_mut().find(|(q, _)| *q == n) {
                Some(e) => e.1 += 1,
                None => out.push((n, 1)),
            }
        }
        out
    }

    fn to_repr(&self) -> QualityRepr {
        let mut states: Vec<u8> = self.codes.iter().copied().collect::<std::collections::BTreeSet<u8>>().into_iter().collect();
        states.sort_unstable();
        let index = |c: u8| states.iter().position(|&s| s == c).unwrap_or(0);
        let mut runs: Vec<(usize, u64)> = Vec::new();
        for &c in self.codes.iter() {
            let s = index(c);
            match runs.last_mut() {
                Some(last) if last.0 == s => last.1 += 1,
                _ => runs.push((s, 1)),
            }
        }
        let states = states
            .into_iter()
            .map(|c| {
                let n = NodeQuality::from_code(c).unwrap_or(NodeQuality::new(Origin::Model, None));
                StateRepr { origin: n.origin, convergence: n.convergence, bridged: n.bridged }
            })
            .collect();
        QualityRepr { states, runs }
    }

    fn from_repr(r: QualityRepr) -> Self {
        let codes_of: Vec<u8> = r.states.iter().map(|s| NodeQuality::new(s.origin, s.convergence).with_bridged(s.bridged).code()).collect();
        let total: u64 = r.runs.iter().map(|&(_, n)| n).fold(0u64, |a, n| a.saturating_add(n));
        if total > MAX_NODES {
            return Self::invalid(format!("the runs cover {total} nodes, more than any table has"));
        }
        let mut codes = Vec::with_capacity(total as usize);
        for &(s, n) in &r.runs {
            let Some(&c) = codes_of.get(s) else {
                return Self::invalid(format!("a run refers to state {s} but only {} states are listed", codes_of.len()));
            };
            codes.extend(std::iter::repeat_n(c, n as usize));
        }
        Self::from_codes(codes)
    }
}

/// Upper bound on the nodes of a quality map read from a file (a guard against a corrupt run length).
const MAX_NODES: u64 = 1 << 28;

impl Serialize for QualityMap {
    fn serialize<S: serde::Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        self.to_repr().serialize(s)
    }
}

impl<'de> Deserialize<'de> for QualityMap {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        // A malformed map must not make the table unreadable: it comes back empty with the reason, and the
        // table loader drops it (the coefficients do not depend on it).
        let v = serde_json::Value::deserialize(d)?;
        Ok(match serde_json::from_value::<QualityRepr>(v) {
            Ok(r) => Self::from_repr(r),
            Err(e) => Self::invalid(format!("not a quality map: {e}")),
        })
    }
}

/// Reads an optional record, taking a malformed one as absent: the records are informational and never decide
/// whether a table can be used.
pub fn lenient<'de, D, T>(d: D) -> Result<Option<T>, D::Error>
where
    D: Deserializer<'de>,
    T: serde::de::DeserializeOwned,
{
    let v = serde_json::Value::deserialize(d)?;
    Ok(serde_json::from_value::<Option<T>>(v).unwrap_or(None))
}

/// Number of CFD cases per convergence status.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default)]
pub struct CaseCounts {
    /// All cases of the matrix.
    pub total: usize,
    /// Cases without a result (their nodes are bridged by interpolation); they are also classified.
    pub failed: usize,
    pub converged: usize,
    pub unfinished: usize,
    pub stalled: usize,
    pub limit_cycle: usize,
    pub diverged: usize,
    pub unknown: usize,
}

impl CaseCounts {
    pub fn add(&mut self, c: Convergence) {
        self.total += 1;
        match c {
            Convergence::Converged => self.converged += 1,
            Convergence::Unfinished => self.unfinished += 1,
            Convergence::Stalled => self.stalled += 1,
            Convergence::LimitCycle => self.limit_cycle += 1,
            Convergence::Diverged => self.diverged += 1,
            Convergence::Unknown => self.unknown += 1,
        }
    }

    pub fn get(&self, c: Convergence) -> usize {
        match c {
            Convergence::Converged => self.converged,
            Convergence::Unfinished => self.unfinished,
            Convergence::Stalled => self.stalled,
            Convergence::LimitCycle => self.limit_cycle,
            Convergence::Diverged => self.diverged,
            Convergence::Unknown => self.unknown,
        }
    }

    /// Cases known not to be converged.
    pub fn unconverged(&self) -> usize {
        Convergence::ALL.iter().filter(|c| c.is_unconverged()).map(|&c| self.get(c)).sum()
    }
}

/// The mesh of one Mach number of a RANS table, which has one mesh per Mach number.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct MachMeshProvenance {
    pub mach: f64,
    /// Identifies the mesh (the hash of its inputs).
    pub mesh_hash: String,
    pub cells: u64,
    pub nodes: u64,
    /// The fin-tip edge refinement of this mesh, when the configuration asks for it (`None` otherwise and in older records).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub tip_refinement: Option<TipRefinementProvenance>,
    /// The near-wake refinement of this mesh, when the configuration asks for it (`None` otherwise and in older records).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub wake_refinement: Option<WakeRefinementProvenance>,
}

/// Whether a RANS mesh has the near-wake box (`aero.cfd.wake_refinement`).
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct WakeRefinementProvenance {
    /// `applied` or `not_applicable` (the shape has no base plane the box can start at).
    pub status: String,
    /// Why it was not applied.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reason: Option<String>,
    /// Largest target size of the size field in the box \[m\] (the tetrahedra come out about 1.27 times it) and the size of
    /// the tetrahedra of the mesh without the box near the base \[m\].
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cap: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub h_ref: Option<f64>,
}

/// The label of a base drag from the empirical model, the default of RANS tables.
pub const BASE_LABEL_MODEL: &str = "model base (default)";
/// The label of the base force RANS integrates on the base: an unqualified cross-check in every case (a single run cannot
/// evaluate the grid and closure sensitivity of the base force).
pub const BASE_LABEL_CFD: &str = "CFD base: unqualified cross-check";

/// Where the base drag of a RANS table comes from, and the CFD base force of the same table next to the model base.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct BaseProvenance {
    /// `model` (the empirical base term, the default) or `cfd` (the force on the base marker).
    pub source: String,
    /// [`BASE_LABEL_MODEL`] or [`BASE_LABEL_CFD`]: the label of the base drag of the table.
    pub label: String,
    /// The label of the CFD base force of the cross-check ([`BASE_LABEL_CFD`]).
    pub crosscheck_label: String,
    /// Why the base drag of the table is the CFD base force (`source = "cfd"`): `rans_base = "cfd"`, or a history without the
    /// per-marker columns (whose axial force is the monitored total, base included). `None` for the model base.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cause: Option<String>,
    /// Per solved Mach number, in increasing order.
    pub per_mach: Vec<BaseCrossCheck>,
}

/// The CFD base force of one Mach number of a RANS table against the model base, and the gates a single run can evaluate.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct BaseCrossCheck {
    pub mach: f64,
    /// The model base of the faces the base marker holds, at angle of attack 0: the base drag of the component build-up and,
    /// with fin trailing edges flush with the base, the base drag of their faces (the real faces on a CAD or STL wall, the
    /// blunted faces of the lens fins on the rebuilt geometry).
    pub model_base: Option<f64>,
    /// The axial force on the base marker of the case at angle of attack 0 (`None` without the per-marker history column).
    pub cfd_base: Option<f64>,
    /// `cfd_base / model_base - 1`.
    pub relative_difference: Option<f64>,
    /// `applied`, `not_applicable` or `not_requested`: the near-wake refinement of the mesh of this Mach number.
    pub wake_refinement: String,
    /// Mean absolute pressure coefficient on the base disk (the base within the base radius), angle of attack 0.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub disk_cp: Option<f64>,
    /// The published band of the mean base pressure coefficient at this Mach number, `[lo, hi]`, and whether it is an
    /// extrapolation of the published data there.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub love_band: Option<[f64; 2]>,
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub love_band_extrapolated: bool,
    /// `converged`, `wake_refined`, `love_band`, `grid_sensitivity`, `closure_sensitivity`, in this order.
    pub gates: Vec<BaseGate>,
}

/// One gate of the CFD base force at one Mach number.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct BaseGate {
    pub name: String,
    /// `pass`, `fail`, `n/a` (the gate does not apply here) or `not_evaluated` (it applies, but the run cannot evaluate it).
    pub verdict: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub detail: Option<String>,
}

impl BaseProvenance {
    /// The record says the base drag of the table is the CFD base force.
    pub fn is_cfd(&self) -> bool {
        self.source == "cfd"
    }
}

/// Whether a RANS mesh has the fin-tip edge refinement.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct TipRefinementProvenance {
    /// `applied`, `fallback` (asked for; the mesh without it is used) or `not_applicable` (the shape has no fin tip face to
    /// refine, or the surface is not a CAD B-rep).
    pub status: String,
    /// Why it was not applied.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reason: Option<String>,
    /// Edge size of the tip curves in the mesh \[m\] (`None`: the mesh has no refinement).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub size: Option<f64>,
}

/// Mesh of a CFD table.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct MeshProvenance {
    /// `aero.cfd.size_factor`: the refinement level of the mesh.
    pub size_factor: Option<f64>,
    /// Target element size at the wall on that level \[m\].
    pub wall_size: Option<f64>,
    /// Cells and nodes of the mesh; of the one mesh of an Euler table, of the largest-Mach mesh of a RANS table (the
    /// meshes of the other Mach numbers are in `per_mach`).
    pub cells: Option<u64>,
    pub nodes: Option<u64>,
    /// RANS: the mesh of every Mach number, in increasing order (empty for Euler, which has one mesh).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub per_mach: Vec<MachMeshProvenance>,
}

/// How the CFD part of a table was made.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct CfdProvenance {
    pub solver: String,
    /// Version string of the solver as detected (`SU2_CFD --help`).
    pub solver_version: Option<String>,
    /// `euler` or `rans`.
    pub model: String,
    pub turbulence_model: Option<String>,
    /// The convective flux scheme: `roe`, `hllc` or `jst`. `None` when the record does not say.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub scheme: Option<String>,
    /// The slope limiter of the second-order stage: `venkatakrishnan` or `van_albada_edge`. `None` for `jst`, which has no
    /// limiter, and when the record does not say.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub limiter: Option<String>,
    /// RANS cases were solved in the non-dimensional formulation (`true`) or in SI units (`false`; always so for Euler).
    /// `None` when the record does not say.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub nondimensional: Option<bool>,
    /// Euler: the slope limiter may be frozen (`true`: in a case whose residuals stopped falling, which then records the
    /// iteration in `limiter_frozen_at` of its `done.json`) or is kept active in every case because the mesh has very flat
    /// tetrahedra (`false`, warning `IY-F550`). `None` for RANS (never frozen), for `jst` and when the record does not say.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub limiter_frozen: Option<bool>,
    /// `panel_mesh` (rebuilt from the CAD geometry), `stl` or `step`.
    pub surface: String,
    pub mesh: MeshProvenance,
    pub cases: CaseCounts,
    /// RANS: the source and label of the base drag and the CFD base force as a cross-check (`None` for Euler and in older
    /// records).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub base: Option<BaseProvenance>,
}

/// How a table was made.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Provenance {
    /// `barrowman`, `panel`, `cfd` or `table`.
    pub method: String,
    pub ignisyeet_version: String,
    /// Commit of the sources the program was built from (None when it was built without git).
    pub ignisyeet_commit: Option<String>,
    /// The cache key of the table (the same value as `source_hash`).
    pub config_hash: String,
    /// Only for `cfd`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cfd: Option<CfdProvenance>,
}

/// The ranges that CFD cases cover.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct ComputedHull {
    /// Lowest and highest Mach number of the usable cases.
    pub mach: Option<[f64; 2]>,
    /// Axisymmetric table: total angle of attack from 0 to the highest computed angle. General table:
    /// lowest and highest computed alpha.
    pub alpha_deg: Option<[f64; 2]>,
    /// General table: lowest and highest computed sideslip angle.
    pub beta_deg: Option<[f64; 2]>,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_cfd_record_without_the_formulation_loads_and_an_unset_one_is_not_written() {
        let old = serde_json::json!({"solver": "SU2", "model": "rans", "scheme": "roe", "surface": "step", "mesh": {}, "cases": {}});
        let p: CfdProvenance = serde_json::from_value(old).unwrap();
        assert_eq!(p.nondimensional, None);
        // `limiter_frozen` is written only when set (an Euler table); an older record reads as unknown.
        assert_eq!(p.limiter_frozen, None);
        assert!(serde_json::to_value(CfdProvenance::default()).unwrap().get("limiter_frozen").is_none());
        for v in [true, false] {
            let set = CfdProvenance { limiter_frozen: Some(v), ..Default::default() };
            let back: CfdProvenance = serde_json::from_value(serde_json::to_value(&set).unwrap()).unwrap();
            assert_eq!(back.limiter_frozen, Some(v));
        }
        assert!(serde_json::to_value(CfdProvenance::default()).unwrap().get("nondimensional").is_none());
        for v in [true, false] {
            let set = CfdProvenance { nondimensional: Some(v), ..Default::default() };
            let written = serde_json::to_value(&set).unwrap();
            assert_eq!(written["nondimensional"], serde_json::json!(v));
            assert_eq!(serde_json::from_value::<CfdProvenance>(written).unwrap(), set);
        }
    }

    #[test]
    fn a_cfd_record_without_the_base_and_the_wake_records_loads_and_they_are_written_only_when_set() {
        let old = serde_json::json!({"solver": "SU2", "model": "rans", "surface": "step", "mesh": {"per_mach": [{"mach": 2.0, "mesh_hash": "a", "cells": 1, "nodes": 1}]}, "cases": {}});
        let p: CfdProvenance = serde_json::from_value(old).unwrap();
        assert!(p.base.is_none() && p.mesh.per_mach[0].wake_refinement.is_none());
        let written = serde_json::to_value(&p).unwrap();
        assert!(written.get("base").is_none() && written["mesh"]["per_mach"][0].get("wake_refinement").is_none(), "{written}");
        let gate = BaseGate { name: "love_band".into(), verdict: "n/a".into(), detail: None };
        let base = BaseProvenance {
            source: "model".into(),
            label: BASE_LABEL_MODEL.into(),
            crosscheck_label: BASE_LABEL_CFD.into(),
            cause: None,
            per_mach: vec![BaseCrossCheck { mach: 2.0, model_base: Some(0.1), cfd_base: Some(0.12), gates: vec![gate], ..Default::default() }],
        };
        let set = CfdProvenance { base: Some(base.clone()), ..p.clone() };
        let json = serde_json::to_value(&set).unwrap();
        assert!(json["base"]["per_mach"][0].get("love_band_extrapolated").is_none() && json["base"]["per_mach"][0].get("disk_cp").is_none());
        assert!(json["base"].get("cause").is_none(), "no cause for the model base: {json}");
        let back: CfdProvenance = serde_json::from_value(json).unwrap();
        assert_eq!(back, set);
        assert!(!back.base.unwrap().is_cfd());
        // The CFD base with its cause: written and read back.
        let cfd = BaseProvenance { source: "cfd".into(), label: BASE_LABEL_CFD.into(), cause: Some("rans_base = \"cfd\"".into()), ..base };
        let set = CfdProvenance { base: Some(cfd), ..p };
        let json = serde_json::to_value(&set).unwrap();
        assert_eq!(json["base"]["cause"], "rans_base = \"cfd\"");
        let back: CfdProvenance = serde_json::from_value(json).unwrap();
        assert_eq!(back, set);
        assert!(back.base.unwrap().is_cfd());
    }

    #[test]
    fn a_cfd_record_without_scheme_and_limiter_loads_and_an_unset_one_is_not_written() {
        let old = serde_json::json!({"solver": "SU2", "model": "rans", "surface": "step", "mesh": {}, "cases": {}});
        let p: CfdProvenance = serde_json::from_value(old).unwrap();
        assert_eq!((p.scheme, p.limiter), (None, None));
        let written = serde_json::to_value(CfdProvenance::default()).unwrap();
        assert!(written.get("scheme").is_none() && written.get("limiter").is_none(), "{written}");
        let set = CfdProvenance { scheme: Some("hllc".into()), limiter: Some("venkatakrishnan".into()), ..Default::default() };
        let back: CfdProvenance = serde_json::from_value(serde_json::to_value(&set).unwrap()).unwrap();
        assert_eq!(back, set);
    }

    #[test]
    fn node_codes_round_trip() {
        for o in Origin::ALL {
            assert_eq!(NodeQuality::from_code(NodeQuality::new(o, None).code()), Some(NodeQuality::new(o, None)));
            for c in Convergence::ALL {
                let n = NodeQuality::new(o, Some(c));
                assert_eq!(NodeQuality::from_code(n.code()), Some(n));
                assert!(n.code() < BRIDGED_BIT);
                let b = n.with_bridged(true);
                assert_eq!(NodeQuality::from_code(b.code()), Some(b));
                assert!(b.code() >= BRIDGED_BIT && b.code() < 2 * BRIDGED_BIT);
                assert_eq!((code_origin_rank(b.code()), code_status_rank(b.code()), code_bridged(b.code())), (o.rank(), c.rank(), true));
                assert_eq!(code_status_rank(n.code()), c.rank(), "the bridged bit does not move the status rank");
            }
        }
        assert!(NodeQuality::from_code(7).is_none(), "an origin rank that does not exist");
        assert!(NodeQuality::from_code(2 * BRIDGED_BIT).is_none(), "a code with a bit above the bridged bit");
    }

    #[test]
    fn the_bridged_mark_is_written_only_when_set_and_old_maps_read_without_it() {
        let plain = NodeQuality::new(Origin::Interpolated, Some(Convergence::Unknown));
        let bridged = plain.with_bridged(true);
        let m = QualityMap::from_nodes([plain, plain, bridged, bridged, bridged, plain]);
        assert_eq!(m.bridged_count(), 3);
        let json = serde_json::to_value(&m).unwrap();
        let states = json["states"].as_array().unwrap();
        assert_eq!(states.len(), 2, "a bridged node is a state of its own");
        let marked: Vec<bool> = states.iter().map(|s| s.get("bridged").is_some()).collect();
        assert_eq!(marked.iter().filter(|&&x| x).count(), 1, "only the state that rests on a failed case carries the key: {json}");
        let back: QualityMap = serde_json::from_value(json).unwrap();
        assert_eq!(back, m);
        assert_eq!(back.node(2), Some(bridged));
        // A map written before the mark existed has none.
        let old: QualityMap =
            serde_json::from_value(serde_json::json!({"states": [{"origin": "computed", "convergence": "stalled"}], "runs": [[0, 4]]})).unwrap();
        assert_eq!(old.bridged_count(), 0);
    }

    #[test]
    fn ranks_order_the_doubt() {
        assert!(Origin::Extrapolated.rank() > Origin::Empirical.rank() && Origin::Empirical.rank() > Origin::Interpolated.rank());
        let r: Vec<u8> = Convergence::ALL.iter().map(|c| c.rank()).collect();
        assert_eq!(r, [1, 3, 4, 5, 6, 2]);
        assert_eq!(Convergence::worst(Convergence::Unknown, Convergence::Stalled), Convergence::Stalled);
        assert_eq!(Convergence::worst(Convergence::Converged, Convergence::Unknown), Convergence::Unknown);
        assert!(!Convergence::Unknown.is_unconverged() && Convergence::Unfinished.is_unconverged());
    }

    #[test]
    fn map_serialises_as_runs_and_reads_back() {
        let a = NodeQuality::new(Origin::Computed, Some(Convergence::Converged));
        let b = NodeQuality::new(Origin::Interpolated, Some(Convergence::Stalled));
        let c = NodeQuality::new(Origin::Empirical, None);
        let m = QualityMap::from_nodes([a, a, a, b, b, a, c, c, c, c]);
        let json = serde_json::to_value(&m).unwrap();
        let runs: Vec<(u64, u64)> = serde_json::from_value(json["runs"].clone()).unwrap();
        assert_eq!(runs.iter().map(|r| r.1).collect::<Vec<_>>(), [3, 2, 1, 4]);
        assert_eq!(json["states"].as_array().unwrap().len(), 3);
        assert_eq!(json["states"][0], serde_json::json!({"origin": "empirical"}), "no convergence key without a case");
        let back: QualityMap = serde_json::from_value(json).unwrap();
        assert_eq!(back, m);
        assert_eq!(back.node(3), Some(b));
        assert_eq!(back.counts().iter().map(|x| x.1).collect::<Vec<_>>(), [4, 2, 4]);
    }

    #[test]
    fn a_malformed_map_is_empty_with_a_reason() {
        let bad: QualityMap = serde_json::from_value(serde_json::json!({"states": [{"origin": "model"}], "runs": [[3, 5]]})).unwrap();
        assert!(bad.is_empty() && bad.problem().unwrap().contains("state 3"), "{:?}", bad.problem());
        let junk: QualityMap = serde_json::from_value(serde_json::json!("nonsense")).unwrap();
        assert!(junk.is_empty() && junk.problem().unwrap().starts_with("not a quality map"));
        let huge: QualityMap = serde_json::from_value(serde_json::json!({"states": [{"origin": "model"}], "runs": [[0, 1u64 << 40]]})).unwrap();
        assert!(huge.is_empty() && huge.problem().is_some());
    }

    #[test]
    fn lenient_records_read_as_absent_when_malformed() {
        #[derive(Deserialize)]
        struct W {
            #[serde(default, deserialize_with = "lenient")]
            p: Option<Provenance>,
        }
        let ok: W = serde_json::from_str(r#"{"p": {"method": "cfd", "extra_key": 1}}"#).unwrap();
        assert_eq!(ok.p.unwrap().method, "cfd");
        let bad: W = serde_json::from_str(r#"{"p": {"method": 7}}"#).unwrap();
        assert!(bad.p.is_none());
        let none: W = serde_json::from_str("{}").unwrap();
        assert!(none.p.is_none());
    }
}
