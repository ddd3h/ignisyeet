// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Research disturbances (`[research]`): forces and moments added to the rocket in free flight, and a roll rate the
//! body is made to follow, for the study of one flight (the reconstruction of a measured attitude, a sensitivity study).
//! They are not part of the rocket model: a flight that carries them is not a prediction of the configured rocket.
//!
//! Each load acts in a window `[t_start, t_end)` that is cut to the free flight (from the rail exit to the parachute
//! deployment or the landing). `start` and `end` are an event (ignition, rail exit, burnout) or a time after ignition,
//! each shifted by its offset; a window without `end` runs to the end of the free flight. The size at time `t` is
//!
//! `(constant + thrust_factor T(t) + table(t - t_start)) exp(-(t - t_start) / decay)`
//!
//! (no decay factor when `decay = 0`), the table interpolated linearly inside its time range and zero outside it. A force
//! acts at a point given by its body station aft of the nose tip and a lateral offset, so it also has a moment about the
//! centre of gravity; a moment is a pure couple. The direction is fixed in the body (`frame = "body"`) or in the
//! launch-site east, north and up (`frame = "launch"`).
//!
//! The roll tracking replaces the roll acceleration by `(p_target(t - t_start) - p) / time_constant` inside its window
//! and inside the time range of its table; outside them the roll follows the dynamics.
//!
//! The flight's steps end at the window edges and at the table times (as at the thrust-curve knots), and which loads
//! act, and on which table segment, is fixed per step by the step start, so no stage of a step sees a switch.

use anyhow::{bail, Result};
use geom::Vec3;
use serde::{Deserialize, Serialize};

/// Times within this of a knot count as on it (as the thrust-curve knots of [`crate::Motor::next_knot`]).
pub const KNOT_EPS: f64 = 1e-9;

/// Event a window of a research load starts or ends at.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Event {
    /// The ignition (t = 0).
    Ignition,
    /// The rail exit of the flight.
    RailExit,
    /// The end of the thrust curve (`Motor::burn_time`).
    Burnout,
}

/// An instant of the flight: an event or a time after ignition \[s\].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum When {
    Event(Event),
    Time(f64),
}

impl When {
    /// The instant in a flight whose rail exit is at `rail_exit` (NaN before it) and whose burnout is at `burnout` \[s\].
    pub fn time(self, rail_exit: f64, burnout: f64) -> f64 {
        match self {
            When::Event(Event::Ignition) => 0.0,
            When::Event(Event::RailExit) => rail_exit,
            When::Event(Event::Burnout) => burnout,
            When::Time(t) => t,
        }
    }

    /// The instant when it is known before the flight (every instant but the rail exit).
    fn known(self, burnout: f64) -> Option<f64> {
        (self != When::Event(Event::RailExit)).then(|| self.time(f64::NAN, burnout))
    }
}

/// Axes the direction of a research load is fixed in.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum LoadFrame {
    /// Body axes: the load turns with the body.
    #[default]
    Body,
    /// The launch-site east, north and up.
    Launch,
}

fn yes() -> bool {
    true
}

fn rail_exit() -> When {
    When::Event(Event::RailExit)
}

/// `[research]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ResearchConfig {
    /// Apply the section (default true); false ignores all of it.
    #[serde(default = "yes")]
    pub enabled: bool,
    /// `[[research.force]]`: forces.
    #[serde(default)]
    pub force: Vec<ForceConfig>,
    /// `[[research.moment]]`: moments (couples).
    #[serde(default)]
    pub moment: Vec<MomentConfig>,
    /// `[research.roll]`: the roll-rate tracking.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub roll: Option<RollConfig>,
}

/// `[[research.force]]`: a force at a body station.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ForceConfig {
    /// Axes of `direction` (default body).
    #[serde(default)]
    pub frame: LoadFrame,
    /// Direction of the force (any length; normalised).
    pub direction: [f64; 3],
    /// Body station of the point of application \[m aft of the nose tip\].
    pub x: f64,
    /// Lateral offset `[y, z]` of the point of application \[m\], body axes (default `[0, 0]`).
    #[serde(default)]
    pub offset: [f64; 2],
    /// Constant part of the size \[N\].
    #[serde(default)]
    pub newtons: f64,
    /// Part proportional to the thrust (0.025: 2.5 % of the thrust).
    #[serde(default)]
    pub thrust_fraction: f64,
    /// Rows `[time after the window start s, N]`, linear inside the time range, zero outside it.
    #[serde(default)]
    pub table: Vec<[f64; 2]>,
    /// Decay time \[s\] of the factor `exp(-(t - t_start) / decay)` on the whole size; 0: no decay.
    #[serde(default)]
    pub decay: f64,
    /// Start of the window (default the rail exit).
    #[serde(default = "rail_exit")]
    pub start: When,
    /// Shift of the start \[s\].
    #[serde(default)]
    pub start_offset: f64,
    /// End of the window; none: the end of the free flight.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub end: Option<When>,
    /// Shift of the end \[s\].
    #[serde(default)]
    pub end_offset: f64,
}

/// `[[research.moment]]`: a pure moment (couple).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MomentConfig {
    /// Axes of `axis` (default body).
    #[serde(default)]
    pub frame: LoadFrame,
    /// Axis of the moment, right-handed (any length; normalised).
    pub axis: [f64; 3],
    /// Constant part of the size \[N m\].
    #[serde(default)]
    pub newton_meters: f64,
    /// Part proportional to the thrust: the thrust times this arm \[m\].
    #[serde(default)]
    pub thrust_arm: f64,
    /// Rows `[time after the window start s, N m]`, linear inside the time range, zero outside it.
    #[serde(default)]
    pub table: Vec<[f64; 2]>,
    /// Decay time \[s\] of the factor `exp(-(t - t_start) / decay)` on the whole size; 0: no decay.
    #[serde(default)]
    pub decay: f64,
    /// Start of the window (default the rail exit).
    #[serde(default = "rail_exit")]
    pub start: When,
    /// Shift of the start \[s\].
    #[serde(default)]
    pub start_offset: f64,
    /// End of the window; none: the end of the free flight.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub end: Option<When>,
    /// Shift of the end \[s\].
    #[serde(default)]
    pub end_offset: f64,
}

/// `[research.roll]`: the body's roll rate follows a table.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RollConfig {
    /// Rows `[time after the window start s, roll rate rad/s]`, at least two, linear in between.
    pub rate: Vec<[f64; 2]>,
    /// Time constant \[s\] of the tracking.
    pub time_constant: f64,
    /// Start of the window (default the rail exit).
    #[serde(default = "rail_exit")]
    pub start: When,
    /// Shift of the start \[s\].
    #[serde(default)]
    pub start_offset: f64,
    /// End of the window; none: the end of the free flight.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub end: Option<When>,
    /// Shift of the end \[s\].
    #[serde(default)]
    pub end_offset: f64,
}

/// The window of a load: start and end with their shifts.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Window {
    pub start: When,
    pub start_offset: f64,
    pub end: Option<When>,
    pub end_offset: f64,
}

impl Window {
    /// `(t_start, t_end)` \[s\] in a flight with the rail exit at `rail_exit` (NaN before it) and the burnout at
    /// `burnout`; `t_end` is infinite without an end.
    pub fn bounds(&self, rail_exit: f64, burnout: f64) -> (f64, f64) {
        let t0 = self.start.time(rail_exit, burnout) + self.start_offset;
        let t1 = self.end.map_or(f64::INFINITY, |e| e.time(rail_exit, burnout) + self.end_offset);
        (t0, t1)
    }

    /// Whether a step starting at `t_step` lies in the window `(t0, t1)`.
    fn holds(t_step: f64, (t0, t1): (f64, f64)) -> bool {
        t_step >= t0 - KNOT_EPS && t_step < t1 - KNOT_EPS
    }
}

/// What a research load is.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum LoadKind {
    /// A force acting at `point` (body axes, from the nose tip: `(-x, y, z)`).
    Force { point: Vec3 },
    /// A pure moment.
    Moment,
}

/// One research load, ready for the flight.
#[derive(Debug, Clone, PartialEq)]
pub struct Load {
    /// Name in messages and in summary.json (`force[0]`, `moment[1]`).
    pub name: String,
    pub kind: LoadKind,
    pub frame: LoadFrame,
    /// Unit direction (force) or axis (moment) in `frame`.
    pub dir: Vec3,
    /// Constant part of the size \[N or N m\].
    pub constant: f64,
    /// Size per newton of thrust (force: a fraction; moment: an arm \[m\]).
    pub thrust_factor: f64,
    /// Rows `[time after the window start, size]`.
    pub table: Vec<[f64; 2]>,
    /// Decay time \[s\]; 0: none.
    pub decay: f64,
    pub window: Window,
}

/// The roll-rate tracking, ready for the flight.
#[derive(Debug, Clone, PartialEq)]
pub struct RollTrack {
    /// Rows `[time after the window start, roll rate rad/s]`.
    pub rate: Vec<[f64; 2]>,
    pub time_constant: f64,
    pub window: Window,
}

/// The research disturbances of a flight.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Research {
    pub loads: Vec<Load>,
    pub roll: Option<RollTrack>,
}

/// What a research entry did in a flight (summary.json `research`).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ResearchRecord {
    /// `force[0]`, `moment[0]` or `roll`.
    pub name: String,
    /// First and last instant it acted \[s\] (None: it never acted).
    pub start_time: Option<f64>,
    pub end_time: Option<f64>,
    /// Integral of the size of a force over time \[N s\] (None for a moment and the roll tracking).
    pub impulse: Option<f64>,
    /// Integral of the size of the moment about the centre of gravity over time \[N m s\] (None for the roll tracking).
    pub angular_impulse: Option<f64>,
}

/// The table segment a step starting at `x` (time after the window start) lies on: the index `k` with
/// `tab[k].0 <= x < tab[k + 1].0` (knots within [`KNOT_EPS`] count as passed); None outside the time range.
fn segment(tab: &[[f64; 2]], x: f64) -> Option<usize> {
    if tab.len() < 2 || x < tab[0][0] - KNOT_EPS || x >= tab[tab.len() - 1][0] - KNOT_EPS {
        return None;
    }
    Some(tab.partition_point(|r| r[0] <= x + KNOT_EPS).saturating_sub(1).min(tab.len() - 2))
}

/// The linear piece of segment `k` at `x`.
fn on_segment(tab: &[[f64; 2]], k: usize, x: f64) -> f64 {
    let ([x0, y0], [x1, y1]) = (tab[k], tab[k + 1]);
    y0 + (x - x0) / (x1 - x0) * (y1 - y0)
}

impl Load {
    /// Size \[N or N m\] at time `t` of a step that started at `t_step`, with the thrust `thrust` \[N\], or None when the
    /// load does not act in that step. `bounds` is the window of the flight.
    pub fn size(&self, t: f64, t_step: f64, bounds: (f64, f64), thrust: f64) -> Option<f64> {
        if !Window::holds(t_step, bounds) {
            return None;
        }
        let x = t - bounds.0;
        let table = segment(&self.table, t_step - bounds.0).map_or(0.0, |k| on_segment(&self.table, k, x));
        let mut v = self.constant + self.thrust_factor * thrust + table;
        if self.decay > 0.0 {
            v *= (-x / self.decay).exp();
        }
        Some(v)
    }
}

impl RollTrack {
    /// Target roll rate \[rad/s\] at time `t` of a step that started at `t_step`, or None when the tracking does not act
    /// in that step (outside the window or the time range of the table).
    pub fn target(&self, t: f64, t_step: f64, bounds: (f64, f64)) -> Option<f64> {
        if !Window::holds(t_step, bounds) {
            return None;
        }
        segment(&self.rate, t_step - bounds.0).map(|k| on_segment(&self.rate, k, t - bounds.0))
    }
}

impl Research {
    /// The window edges and table times \[s\] of a flight with the rail exit at `rail_exit` and the burnout at `burnout`,
    /// sorted: the steps of the free flight end on them.
    pub fn knots(&self, rail_exit: f64, burnout: f64) -> Vec<f64> {
        let mut k = Vec::new();
        let mut add = |w: &Window, tab: &[[f64; 2]]| {
            let (t0, t1) = w.bounds(rail_exit, burnout);
            k.push(t0);
            k.push(t1);
            k.extend(tab.iter().map(|r| t0 + r[0]));
        };
        for l in &self.loads {
            add(&l.window, &l.table);
        }
        if let Some(r) = &self.roll {
            add(&r.window, &r.rate);
        }
        k.retain(|t| t.is_finite());
        k.sort_by(f64::total_cmp);
        k.dedup();
        k
    }

    /// The first knot later than `t` (by more than [`KNOT_EPS`]).
    pub fn next_knot(knots: &[f64], t: f64) -> Option<f64> {
        knots.get(knots.partition_point(|&k| k <= t + KNOT_EPS)).copied()
    }

    /// Whether `t` is on a knot (a step starting there may switch a load).
    pub fn on_knot(knots: &[f64], t: f64) -> bool {
        let i = knots.partition_point(|&k| k < t - KNOT_EPS);
        knots.get(i).is_some_and(|&k| (k - t).abs() <= KNOT_EPS)
    }

    /// Counts for the warning: forces, moments, roll tracking.
    pub fn counts(&self) -> (usize, usize, bool) {
        let forces = self.loads.iter().filter(|l| matches!(l.kind, LoadKind::Force { .. })).count();
        (forces, self.loads.len() - forces, self.roll.is_some())
    }
}

fn window(start: When, start_offset: f64, end: Option<When>, end_offset: f64) -> Window {
    Window { start, start_offset, end, end_offset }
}

fn unit(key: &str, v: [f64; 3]) -> Result<Vec3> {
    let d = Vec3::new(v[0], v[1], v[2]);
    let n = d.norm();
    if !(n.is_finite() && n > 0.0) {
        bail!("[IY-C147] {key} must be a finite vector of nonzero length, found [{}, {}, {}]", v[0], v[1], v[2]);
    }
    Ok(d / n)
}

fn finite(key: &str, v: f64) -> Result<()> {
    if !v.is_finite() {
        bail!("[IY-C009] {key} must be a finite number, found {v}");
    }
    Ok(())
}

fn check_table(key: &str, tab: &[[f64; 2]], min_rows: usize) -> Result<()> {
    let bad = tab.len() < min_rows || tab.iter().flatten().any(|v| !v.is_finite()) || tab.windows(2).any(|w| w[1][0] <= w[0][0]);
    if bad {
        let need = if min_rows > 1 { format!("at least {min_rows} rows") } else { "rows".to_string() };
        bail!("[IY-C148] {key} must hold {need} [time, value] of finite numbers with strictly increasing times");
    }
    Ok(())
}

fn check_window(key: &str, w: &Window, burnout: f64) -> Result<()> {
    for (part, when, offset) in [("start", Some(w.start), w.start_offset), ("end", w.end, w.end_offset)] {
        finite(&format!("{key}.{part}_offset"), offset)?;
        if let Some(When::Time(t)) = when {
            finite(&format!("{key}.{part}"), t)?;
        }
    }
    // A window whose two ends are known before the flight must not be empty. With one end at the rail exit it is
    // known only in the flight; an empty one then never acts (summary.json shows it).
    let same_event = matches!((w.start, w.end), (When::Event(a), Some(When::Event(b))) if a == b);
    let known = match (w.start.known(burnout), w.end.and_then(|e| e.known(burnout))) {
        (Some(a), Some(b)) => Some((a + w.start_offset, b + w.end_offset)),
        _ if same_event => Some((w.start_offset, w.end_offset)),
        _ => None,
    };
    if let Some((t0, t1)) = known {
        if t1 <= t0 {
            bail!("[IY-C149] {key}: the window ends at {t1} s, not after its start at {t0} s");
        }
    }
    Ok(())
}

impl ResearchConfig {
    /// The disturbances of the section, checked: None when `enabled = false`. `burnout` \[s\] is the end of the thrust
    /// curve (for the windows that are known before the flight).
    pub fn build(&self, burnout: f64) -> Result<Option<Research>> {
        if !self.enabled {
            return Ok(None);
        }
        let mut loads = Vec::new();
        for (i, f) in self.force.iter().enumerate() {
            let key = format!("research.force[{i}]");
            let dir = unit(&format!("{key}.direction"), f.direction)?;
            for (k, v) in [("x", f.x), ("offset[0]", f.offset[0]), ("offset[1]", f.offset[1]), ("newtons", f.newtons), ("thrust_fraction", f.thrust_fraction)] {
                finite(&format!("{key}.{k}"), v)?;
            }
            check_table(&format!("{key}.table"), &f.table, 0)?;
            decay_ok(&format!("{key}.decay"), f.decay)?;
            let w = window(f.start, f.start_offset, f.end, f.end_offset);
            check_window(&key, &w, burnout)?;
            loads.push(Load {
                name: format!("force[{i}]"),
                kind: LoadKind::Force { point: Vec3::new(-f.x, f.offset[0], f.offset[1]) },
                frame: f.frame,
                dir,
                constant: f.newtons,
                thrust_factor: f.thrust_fraction,
                table: f.table.clone(),
                decay: f.decay,
                window: w,
            });
        }
        for (i, m) in self.moment.iter().enumerate() {
            let key = format!("research.moment[{i}]");
            let dir = unit(&format!("{key}.axis"), m.axis)?;
            for (k, v) in [("newton_meters", m.newton_meters), ("thrust_arm", m.thrust_arm)] {
                finite(&format!("{key}.{k}"), v)?;
            }
            check_table(&format!("{key}.table"), &m.table, 0)?;
            decay_ok(&format!("{key}.decay"), m.decay)?;
            let w = window(m.start, m.start_offset, m.end, m.end_offset);
            check_window(&key, &w, burnout)?;
            loads.push(Load {
                name: format!("moment[{i}]"),
                kind: LoadKind::Moment,
                frame: m.frame,
                dir,
                constant: m.newton_meters,
                thrust_factor: m.thrust_arm,
                table: m.table.clone(),
                decay: m.decay,
                window: w,
            });
        }
        let roll = match &self.roll {
            None => None,
            Some(r) => {
                check_table("research.roll.rate", &r.rate, 2)?;
                if !(r.time_constant.is_finite() && r.time_constant > 0.0) {
                    bail!("[IY-C010] research.roll.time_constant must be a finite number > 0, found {}", r.time_constant);
                }
                let w = window(r.start, r.start_offset, r.end, r.end_offset);
                check_window("research.roll", &w, burnout)?;
                Some(RollTrack { rate: r.rate.clone(), time_constant: r.time_constant, window: w })
            }
        };
        Ok(Some(Research { loads, roll }))
    }
}

fn decay_ok(key: &str, v: f64) -> Result<()> {
    if !(v.is_finite() && v >= 0.0) {
        bail!("[IY-C011] {key} must be a finite number >= 0, found {v}");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(text: &str) -> ResearchConfig {
        toml::from_str(text).unwrap()
    }

    #[test]
    fn keys_events_and_defaults() {
        let c = parse(
            "[[force]]\ndirection = [0, 0, -2]\nx = 1.3\nthrust_fraction = 0.02\nend = \"burnout\"\n\
             [[force]]\nframe = \"launch\"\ndirection = [1, 0, 0]\nx = 0.5\nnewtons = 3\nstart = 0.2\nstart_offset = 0.1\nend = 0.6\n\
             [[moment]]\naxis = [0, 1, 0]\nnewton_meters = 3.5\ndecay = 0.1\n\
             [roll]\nrate = [[0, 1], [2, -2]]\ntime_constant = 0.01\nstart = \"ignition\"\n",
        );
        assert!(c.enabled);
        let r = c.build(2.4).unwrap().unwrap();
        assert_eq!(r.counts(), (2, 1, true));
        let f0 = &r.loads[0];
        assert_eq!((f0.frame, f0.dir, f0.thrust_factor), (LoadFrame::Body, Vec3::new(0.0, 0.0, -1.0), 0.02));
        assert_eq!(f0.kind, LoadKind::Force { point: Vec3::new(-1.3, 0.0, 0.0) });
        assert_eq!(f0.window.bounds(0.45, 2.4), (0.45, 2.4));
        let f1 = &r.loads[1];
        assert_eq!((f1.frame, f1.constant), (LoadFrame::Launch, 3.0));
        let (a, b) = f1.window.bounds(0.45, 2.4);
        assert!((a - 0.3).abs() < 1e-15 && b == 0.6, "{a} {b}");
        assert_eq!(r.loads[2].window.bounds(0.45, 2.4), (0.45, f64::INFINITY));
        assert_eq!(r.roll.as_ref().unwrap().window.bounds(0.45, 2.4), (0.0, f64::INFINITY));
        // Off: no disturbances, whatever the entries say.
        let off = ResearchConfig { enabled: false, ..c };
        assert!(off.build(2.4).unwrap().is_none());
        // Unknown keys and frames are refused when the table is read.
        assert!(toml::from_str::<ResearchConfig>("[[force]]\ndirection = [0, 0, 1]\nx = 1\nsize = 2\n").is_err());
        assert!(toml::from_str::<ResearchConfig>("[[force]]\nframe = \"earth\"\ndirection = [0, 0, 1]\nx = 1\n").is_err());
        assert!(toml::from_str::<ResearchConfig>("[[force]]\ndirection = [0, 0, 1]\n").is_err(), "x is required");
        assert!(toml::from_str::<ResearchConfig>("[[force]]\ndirection = [0, 0, 1]\nx = 1\nstart = \"apogee\"\n").is_err());
    }

    #[test]
    fn checks_name_the_key() {
        let e = |text: &str| format!("{:#}", parse(text).build(2.4).unwrap_err());
        assert!(e("[[force]]\ndirection = [0, 0, 0]\nx = 1\n").contains("[IY-C147] research.force[0].direction"));
        assert!(e("[[moment]]\naxis = [0, 0, 0]\n").contains("[IY-C147] research.moment[0].axis"));
        assert!(e("[[force]]\ndirection = [0, 1, 0]\nx = nan\n").contains("[IY-C009] research.force[0].x"));
        assert!(e("[[force]]\ndirection = [0, 1, 0]\nx = 1\ntable = [[0, 1], [0, 2]]\n").contains("[IY-C148] research.force[0].table"));
        assert!(e("[[force]]\ndirection = [0, 1, 0]\nx = 1\ndecay = -1\n").contains("[IY-C011] research.force[0].decay"));
        assert!(e("[[force]]\ndirection = [0, 1, 0]\nx = 1\nstart = 1.0\nend = 0.5\n").contains("[IY-C149] research.force[0]"));
        assert!(e("[[force]]\ndirection = [0, 1, 0]\nx = 1\nstart = \"burnout\"\nend = 2.0\n").contains("[IY-C149]"));
        assert!(e("[[force]]\ndirection = [0, 1, 0]\nx = 1\nstart = \"rail_exit\"\nend = \"rail_exit\"\n").contains("[IY-C149]"));
        assert!(e("[roll]\nrate = [[0, 1]]\ntime_constant = 0.01\n").contains("[IY-C148] research.roll.rate must hold at least 2 rows"));
        assert!(e("[roll]\nrate = [[0, 1], [1, 1]]\ntime_constant = 0\n").contains("[IY-C010] research.roll.time_constant"));
        // A window with one end at the rail exit is known only in the flight.
        assert!(parse("[[force]]\ndirection = [0, 1, 0]\nx = 1\nstart = \"rail_exit\"\nend = 0.1\n").build(2.4).is_ok());
        assert!(parse("[[force]]\ndirection = [0, 1, 0]\nx = 1\nstart = \"rail_exit\"\nend = \"rail_exit\"\nend_offset = 0.2\n").build(2.4).is_ok());
    }

    #[test]
    fn size_window_table_and_decay() {
        let l = Load {
            name: "force[0]".into(),
            kind: LoadKind::Force { point: Vec3::ZERO },
            frame: LoadFrame::Body,
            dir: Vec3::new(0.0, 1.0, 0.0),
            constant: 2.0,
            thrust_factor: 0.1,
            table: vec![[0.0, 0.0], [0.2, 4.0], [0.4, 0.0]],
            decay: 0.0,
            window: window(When::Time(1.0), 0.0, Some(When::Time(2.0)), 0.0),
        };
        let b = l.window.bounds(f64::NAN, 3.0);
        // Before and after the window, and a step that starts on the end, see nothing.
        assert_eq!(l.size(0.9, 0.9, b, 100.0), None);
        assert_eq!(l.size(2.0, 2.0, b, 100.0), None);
        // Inside: constant + fraction of the thrust + the table on the segment of the step start.
        assert!((l.size(1.1, 1.0, b, 100.0).unwrap() - (2.0 + 10.0 + 2.0)).abs() < 1e-12);
        assert!((l.size(1.3, 1.2, b, 100.0).unwrap() - (12.0 + 2.0)).abs() < 1e-12);
        // The stage at the end of a step that ends on a table knot stays on the segment of the step.
        assert!((l.size(1.2, 1.1, b, 100.0).unwrap() - 16.0).abs() < 1e-12);
        // Past the time range of the table its part is zero.
        assert_eq!(l.size(1.5, 1.45, b, 100.0), Some(12.0));
        let d = Load { decay: 0.5, ..l.clone() };
        assert!((d.size(1.5, 1.45, b, 100.0).unwrap() - 12.0 * (-1.0f64).exp()).abs() < 1e-12);
        // A window at the rail exit waits for it.
        let r = Load { window: window(When::Event(Event::RailExit), 0.0, None, 0.0), ..l };
        assert_eq!(r.size(0.3, 0.3, r.window.bounds(f64::NAN, 3.0), 0.0), None);
        assert!(r.size(0.5, 0.5, r.window.bounds(0.45, 3.0), 0.0).is_some());
    }

    #[test]
    fn roll_target_and_knots() {
        let r = RollTrack { rate: vec![[0.0, 1.0], [1.0, 3.0]], time_constant: 0.01, window: window(When::Event(Event::RailExit), 0.0, None, 0.0) };
        let b = r.window.bounds(0.5, 2.0);
        assert_eq!(r.target(0.4, 0.4, b), None);
        assert!((r.target(1.0, 0.9, b).unwrap() - 2.0).abs() < 1e-12);
        // Outside the time range of the table the roll is free.
        assert_eq!(r.target(1.6, 1.5, b), None);
        let res = Research {
            loads: vec![Load {
                name: "moment[0]".into(),
                kind: LoadKind::Moment,
                frame: LoadFrame::Body,
                dir: Vec3::new(0.0, 1.0, 0.0),
                constant: 1.0,
                thrust_factor: 0.0,
                table: vec![],
                decay: 0.0,
                window: window(When::Event(Event::RailExit), 0.1, Some(When::Event(Event::Burnout)), 0.0),
            }],
            roll: Some(r),
        };
        let k = res.knots(0.5, 2.0);
        assert_eq!(k, vec![0.5, 0.6, 1.5, 2.0]);
        assert_eq!(Research::next_knot(&k, 0.55), Some(0.6));
        assert_eq!(Research::next_knot(&k, 0.6 - 1e-12), Some(1.5));
        assert_eq!(Research::next_knot(&k, 2.0), None);
        assert!(Research::on_knot(&k, 1.5) && Research::on_knot(&k, 1.5 + 1e-10) && !Research::on_knot(&k, 1.4));
    }
}
