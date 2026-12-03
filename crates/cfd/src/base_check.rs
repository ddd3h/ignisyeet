// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! The CFD base force of a RANS table as a labelled cross-check of the model base.
//!
//! A RANS table takes its base drag from the empirical model (`rans_base = "model"`, the default) or from the force RANS
//! integrates on the base marker (`rans_base = "cfd"`). Either way the record of the table ([`aero::quality::BaseProvenance`],
//! in the provenance of the sidecar and in `cfd_report.json`) holds, per solved Mach number, the CFD base force of the case at
//! angle of attack 0 next to the model base and their relative difference: the base marker force is in every history, so the
//! cross-check costs nothing. The label of the base drag of the table is [`aero::quality::BASE_LABEL_MODEL`] or
//! [`aero::quality::BASE_LABEL_CFD`]; the CFD base force is never more than an unqualified cross-check.
//!
//! # Gates
//!
//! The CFD base force depends on the near-wake mesh and on the compressibility correction of the turbulence model. A single
//! run evaluates three gates per Mach number, and lists the two it cannot evaluate:
//!
//! * `converged`: every case at angle of attack 0 of the Mach number is converged by its classification (class `converged`,
//!   status `converged` in `cfd_cases.csv`, RANS verdict `converged`); `stalled`, `unfinished` and failed cases fail it;
//! * `wake_refined`: the mesh of the Mach number has the near-wake box ([`crate::wake_box`]);
//! * `love_band`: the mean absolute pressure coefficient on the base disk (the base within the base radius, from
//!   `surface_flow.vtk` of the case at angle of attack 0) lies inside the band of the published base pressure of bodies of
//!   revolution with turbulent boundary layers ([`LOVE_BAND`]); `n/a` outside Mach 1.0 to 4.5 and for a boat-tailed body
//!   (the data are for cylindrical afterbodies);
//! * `grid_sensitivity` and `closure_sensitivity`: `not_evaluated` (they need a second wake level and two closure variants).
//!
//! A gate that fails or is not evaluated tells why a value is worse than unqualified; no combination of them qualifies it.

use crate::case::CaseSpec;
use crate::convergence::Status;
use crate::runner::CaseOutcome;
use crate::wake_box::WakeRecord;
use aero::quality::{BaseCrossCheck, BaseGate, BaseProvenance, BASE_LABEL_CFD, BASE_LABEL_MODEL};
use std::path::Path;

/// The band of the mean base pressure coefficient `|Cp|` over Mach number: `(Mach, lo, hi, upper edge extrapolated)`. Lower
/// edge: the body-alone curve of Love (NACA RM L53C02, Fig. 18) less a reading tolerance (0.012 up to Mach 2.0, 0.006 above,
/// and 0.02 more below Mach 1.4); upper edge: Love's curve of a body with thick fins (Fig. 35 of the same work as NACA TN
/// 3819) plus the tolerance. Fig. 35 ends at Mach 3.0: above it the upper edge is 1.30 times the body-alone value (the ratio
/// at Mach 3.0), an extrapolation.
#[allow(clippy::approx_constant)] // Mach 2.718, not e
pub const LOVE_BAND: [(f64, f64, f64, bool); 8] = [
    (1.077, 0.156, 0.332, false),
    (1.293, 0.1535, 0.309, false),
    (1.832, 0.145, 0.240, false),
    (2.375, 0.1175, 0.158, false),
    (2.718, 0.1025, 0.143, false),
    (3.147, 0.088, 0.128, true),
    (3.734, 0.066, 0.100, true),
    (4.3, 0.050, 0.079, true),
];
/// The Mach range of the published data; outside it the gate does not apply.
pub const LOVE_MACH_RANGE: (f64, f64) = (1.0, 4.5);
/// The end of Love's finned-body curve: above it the upper edge of the band is an extrapolation.
pub const LOVE_FINNED_MACH_MAX: f64 = 3.0;

/// The band at one Mach number.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Band {
    pub lo: f64,
    pub hi: f64,
    /// The upper edge is an extrapolation of the published data (above Mach 3.0), or the Mach number lies between the range of
    /// the data and the first or last row of the table, whose values are held.
    pub extrapolated: bool,
}

/// The band at `mach`, linear in Mach between the rows of [`LOVE_BAND`] and held at the first and last row out to
/// [`LOVE_MACH_RANGE`]; `None` outside that range. The band is flagged as an extrapolation wherever it depends on an
/// extrapolated row: above the last row of the finned-body curve (Mach 2.718), and where it holds an end row.
pub fn love_band(mach: f64) -> Option<Band> {
    if !(LOVE_MACH_RANGE.0..=LOVE_MACH_RANGE.1).contains(&mach) {
        return None;
    }
    let (first, last) = (LOVE_BAND[0], LOVE_BAND[LOVE_BAND.len() - 1]);
    if mach <= first.0 {
        return Some(Band { lo: first.1, hi: first.2, extrapolated: mach < first.0 });
    }
    if mach >= last.0 {
        return Some(Band { lo: last.1, hi: last.2, extrapolated: true });
    }
    let k = LOVE_BAND.windows(2).position(|w| mach <= w[1].0).unwrap_or(LOVE_BAND.len() - 2);
    let (a, b) = (LOVE_BAND[k], LOVE_BAND[k + 1]);
    let s = (mach - a.0) / (b.0 - a.0);
    let extrapolated = (s > 0.0 && b.3) || (s < 1.0 && a.3);
    Some(Band { lo: a.1 + s * (b.1 - a.1), hi: a.2 + s * (b.2 - a.2), extrapolated })
}

/// Mean absolute pressure coefficient on the base disk of SU2's legacy-VTK surface file `text`: the area mean of
/// `Pressure_Coefficient` over the cells whose nodes all lie on the base plane `x = length` (within `1e-4 length`) and whose
/// centre lies within `base_radius` of the axis (each cell takes the mean of its nodes), as an absolute value.
pub fn base_disk_cp(text: &str, length: f64, base_radius: f64) -> Result<f64, String> {
    let mut tok = text.split_ascii_whitespace();
    let find = |tok: &mut std::str::SplitAsciiWhitespace<'_>, key: &str| -> Result<(), String> {
        tok.by_ref().find(|t| *t == key).map(|_| ()).ok_or_else(|| format!("no {key} section"))
    };
    let num = |t: Option<&str>, what: &str| -> Result<f64, String> { t.and_then(|v| v.parse::<f64>().ok()).ok_or_else(|| format!("bad {what}")) };
    let count = |t: Option<&str>, what: &str| -> Result<usize, String> { t.and_then(|v| v.parse::<usize>().ok()).ok_or_else(|| format!("bad {what}")) };
    find(&mut tok, "POINTS")?;
    let n = count(tok.next(), "point count")?;
    tok.next(); // the type
    let mut xyz = Vec::with_capacity(3 * n);
    for _ in 0..3 * n {
        xyz.push(num(tok.next(), "point")?);
    }
    find(&mut tok, "CELLS")?;
    let m = count(tok.next(), "cell count")?;
    tok.next(); // the length of the connectivity
    let mut cells: Vec<Vec<usize>> = Vec::with_capacity(m);
    for _ in 0..m {
        let k = count(tok.next(), "cell")?;
        let mut c = Vec::with_capacity(k);
        for _ in 0..k {
            let i = count(tok.next(), "cell node")?;
            if i >= n {
                return Err(format!("cell node {i} beyond the {n} points"));
            }
            c.push(i);
        }
        cells.push(c);
    }
    // The fields of POINT_DATA, each `SCALARS <name> <type> [1]` + `LOOKUP_TABLE default` + n values.
    let mut cp: Option<Vec<f64>> = None;
    while let Some(t) = tok.next() {
        if t != "SCALARS" {
            continue;
        }
        if tok.next() == Some("Pressure_Coefficient") {
            find(&mut tok, "default")?;
            let mut v = Vec::with_capacity(n);
            for _ in 0..n {
                v.push(num(tok.next(), "Pressure_Coefficient value")?);
            }
            cp = Some(v);
            break;
        }
    }
    let cp = cp.ok_or("no Pressure_Coefficient field")?;
    let tol = 1e-4 * length;
    let p = |i: usize| [xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]];
    let (mut area, mut sum) = (0.0, 0.0);
    for c in cells.iter().filter(|c| c.len() >= 3 && c.iter().all(|&i| (xyz[3 * i] - length).abs() <= tol)) {
        let k = c.len() as f64;
        let centre = [1, 2].map(|j| c.iter().map(|&i| xyz[3 * i + j]).sum::<f64>() / k);
        if (centre[0] * centre[0] + centre[1] * centre[1]).sqrt() > base_radius + tol {
            continue;
        }
        // Fan triangulation of the polygon.
        let a0 = p(c[0]);
        let mut a = 0.0;
        for w in c[1..].windows(2) {
            let (b, d) = (p(w[0]), p(w[1]));
            let (u, v) = ([b[0] - a0[0], b[1] - a0[1], b[2] - a0[2]], [d[0] - a0[0], d[1] - a0[1], d[2] - a0[2]]);
            let x = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
            a += 0.5 * (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        }
        area += a;
        sum += a * c.iter().map(|&i| cp[i]).sum::<f64>() / k;
    }
    if area <= 0.0 {
        return Err("no cell of the surface file lies on the base disk".into());
    }
    Ok((sum / area).abs())
}

/// The near-wake refinement of the mesh of one Mach number as the gates see it.
#[derive(Debug, Clone, PartialEq)]
pub enum WakeState {
    Applied,
    NotRequested,
    NotApplicable(String),
}

impl WakeState {
    pub fn of(record: Option<&WakeRecord>) -> Self {
        match record {
            Some(r) if r.is_applied() => WakeState::Applied,
            Some(r) => WakeState::NotApplicable(r.reason.clone().unwrap_or_default()),
            None => WakeState::NotRequested,
        }
    }

    fn name(&self) -> &'static str {
        match self {
            WakeState::Applied => "applied",
            WakeState::NotRequested => "not_requested",
            WakeState::NotApplicable(_) => "not_applicable",
        }
    }
}

/// The convergence of one case at angle of attack 0 as `cfd_cases.csv` writes it: its directory, its class (`convergence`),
/// its `status` (`converged`, `unconverged`, `accepted`, `failed`) and its RANS verdict (`rans_verdict`, empty for a case
/// without a result).
#[derive(Debug, Clone, PartialEq)]
pub struct CaseState {
    pub case: String,
    pub class: Status,
    pub status: &'static str,
    pub verdict: &'static str,
}

impl CaseState {
    pub fn of(o: &CaseOutcome) -> Self {
        let r = o.result.as_ref();
        CaseState { case: o.spec.dir_name(), class: o.convergence().status, status: crate::runner::csv_status(r), verdict: crate::runner::rans_verdict_name(r) }
    }

    /// Converged by all three.
    fn ok(&self) -> bool {
        self.class == Status::Converged && self.status == "converged" && self.verdict == "converged"
    }
}

/// What the gates of one Mach number read.
#[derive(Debug, Clone, PartialEq)]
pub struct MachFacts {
    pub mach: f64,
    /// The cases at angle of attack 0 (every sideslip angle, no roll case).
    pub cases: Vec<CaseState>,
    pub wake: WakeState,
    /// The mean `|Cp|` on the base disk of the case at angle of attack 0 and zero sideslip, or why it is not known.
    pub disk_cp: Result<f64, String>,
    /// The body is boat-tailed (the published band is for cylindrical afterbodies).
    pub boattail: bool,
}

fn gate(name: &str, verdict: &str, detail: impl Into<String>) -> BaseGate {
    BaseGate { name: name.into(), verdict: verdict.into(), detail: Some(detail.into()) }
}

/// The gates of one Mach number (see the module documentation), in the order of the record, and the band used.
pub fn gates(f: &MachFacts) -> (Vec<BaseGate>, Option<Band>) {
    let mut g = Vec::with_capacity(5);
    let bad: Vec<String> = f
        .cases
        .iter()
        .filter(|c| !c.ok())
        .map(|c| format!("{}: class {}, status {}, rans_verdict {}", c.case, c.class.name(), c.status, if c.verdict.is_empty() { "-" } else { c.verdict }))
        .collect();
    g.push(if f.cases.is_empty() {
        gate("converged", "not_evaluated", "no case at angle of attack 0")
    } else if bad.is_empty() {
        gate("converged", "pass", "every case at angle of attack 0 is converged (class, status, rans_verdict)")
    } else {
        gate("converged", "fail", bad.join("; "))
    });
    g.push(match &f.wake {
        WakeState::Applied => gate("wake_refined", "pass", "the mesh has the near-wake box"),
        WakeState::NotRequested => gate("wake_refined", "fail", "wake_refinement = false: the near wake has the cells of the mesh without the box"),
        WakeState::NotApplicable(why) => gate("wake_refined", "fail", format!("not applicable: {why}")),
    });
    let band = love_band(f.mach);
    g.push(match (band, &f.disk_cp) {
        (None, _) => gate(
            "love_band",
            "n/a",
            format!("Mach {} is outside the Mach range {} to {} of the published base pressure", f.mach, LOVE_MACH_RANGE.0, LOVE_MACH_RANGE.1),
        ),
        (Some(_), _) if f.boattail => gate("love_band", "n/a", "a boat-tailed body: the published base pressure is that of cylindrical afterbodies"),
        (Some(_), Err(why)) => gate("love_band", "not_evaluated", format!("the base pressure is not known: {why}")),
        (Some(b), Ok(cp)) => {
            let inside = (b.lo..=b.hi).contains(cp);
            let note = if b.extrapolated { " (the band is an extrapolation of the published data at this Mach number)" } else { "" };
            let detail = format!("mean |Cp| of the base disk {cp:.4} {} [{:.4}, {:.4}]{note}", if inside { "inside" } else { "outside" }, b.lo, b.hi);
            gate("love_band", if inside { "pass" } else { "fail" }, detail)
        }
    });
    g.push(gate(
        "grid_sensitivity",
        "not_evaluated",
        "a single run has one near-wake mesh: the change of the base force with the wake cells needs a second wake level",
    ));
    g.push(gate(
        "closure_sensitivity",
        "not_evaluated",
        "a single run has one turbulence model: the change of the base force with the closure needs the variants of the model",
    ));
    (g, band.filter(|_| !f.boattail))
}

/// The record of one Mach number: the CFD base `cfd_base` against the model base `model_base` and the gates of `facts`.
pub fn crosscheck(facts: &MachFacts, model_base: f64, cfd_base: Option<f64>) -> BaseCrossCheck {
    let (gates, band) = gates(facts);
    BaseCrossCheck {
        mach: facts.mach,
        model_base: model_base.is_finite().then_some(model_base),
        cfd_base,
        relative_difference: cfd_base.filter(|_| model_base.is_finite() && model_base > 0.0).map(|c| c / model_base - 1.0),
        wake_refinement: facts.wake.name().into(),
        disk_cp: facts.disk_cp.as_ref().ok().copied(),
        love_band: band.map(|b| [b.lo, b.hi]),
        love_band_extrapolated: band.is_some_and(|b| b.extrapolated),
        gates,
    }
}

/// Why the base drag of a table is the CFD base force: `rans_base = "cfd"` ...
pub const CAUSE_CONFIGURED: &str = "rans_base = \"cfd\"";
/// ... or histories of some of the cases without the per-marker `CFx` columns, whose axial force is the monitored total with the
/// base, so that the table takes the base from CFD for all of them (IY-F505) ...
pub const CAUSE_MARKERS_MISSING: &str = "some histories have no per-marker CFx columns, so the table takes the base from CFD for all cases, IY-F505";
/// ... or no history with them: the axial force of every case is the monitored total with the base (IY-F506).
pub const CAUSE_MARKERS_ABSENT: &str =
    "no history has the per-marker CFx columns, so the axial force of every case is the monitored total with the base, IY-F506";

/// The record of a RANS table: `cfd_cause` is why the base drag of the table is the CFD base force ([`CAUSE_CONFIGURED`],
/// [`CAUSE_MARKERS_MISSING`], [`CAUSE_MARKERS_ABSENT`]); `None`: the model base.
pub fn provenance(cfd_cause: Option<&str>, per_mach: Vec<BaseCrossCheck>) -> BaseProvenance {
    let cfd = cfd_cause.is_some();
    BaseProvenance {
        source: if cfd { "cfd" } else { "model" }.into(),
        label: if cfd { BASE_LABEL_CFD } else { BASE_LABEL_MODEL }.into(),
        crosscheck_label: BASE_LABEL_CFD.into(),
        cause: cfd_cause.map(str::to_string),
        per_mach,
    }
}

/// The facts of every solved Mach number of a RANS run: the cases at angle of attack 0, the near-wake record of the mesh of
/// each Mach number (`wake_of`), the disk pressure of the case at zero sideslip from its surface file below `work`.
pub fn facts(
    results: &[CaseOutcome],
    wake_of: &dyn Fn(f64) -> Option<WakeRecord>,
    work: &Path,
    length: f64,
    base_radius: f64,
    boattail: bool,
) -> Vec<MachFacts> {
    let mut machs: Vec<f64> = results.iter().filter(|r| !r.spec.is_roll()).map(|r| r.spec.mach).collect();
    machs.sort_by(f64::total_cmp);
    machs.dedup();
    machs
        .into_iter()
        .map(|mach| {
            let zero: Vec<&CaseOutcome> = results.iter().filter(|r| !r.spec.is_roll() && r.spec.mach == mach && r.spec.alpha_deg == 0.0).collect();
            let disk_cp = match zero.iter().find(|r| r.spec.beta_deg == 0.0) {
                Some(r) => {
                    let p = r.spec.dir(work).join("surface_flow.vtk");
                    std::fs::read_to_string(&p).map_err(|e| format!("{} cannot be read ({e})", p.display())).and_then(|t| base_disk_cp(&t, length, base_radius))
                }
                None => Err("no case at angle of attack 0 and zero sideslip".into()),
            };
            MachFacts { mach, cases: zero.iter().map(|r| CaseState::of(r)).collect(), wake: WakeState::of(wake_of(mach).as_ref()), disk_cp, boattail }
        })
        .collect()
}

/// The CFD base force of the case at angle of attack 0 and zero sideslip of `mach` (`None` without the per-marker column).
pub fn cfd_base_at(results: &[CaseOutcome], mach: f64) -> Option<f64> {
    results.iter().find(|r| r.spec == CaseSpec::new(mach, 0.0)).and_then(|r| r.result.as_ref()).and_then(|r| r.axial).and_then(|a| a.base_cfx)
}

/// The warning of a table whose base drag is the CFD base force (`rans_base = "cfd"`): the label, and the Mach numbers where a
/// gate fails or is not evaluated. `None` for a table with the model base.
pub fn cfd_base_warning(p: &BaseProvenance) -> Option<String> {
    if !p.is_cfd() {
        return None;
    }
    let mut each = Vec::new();
    for m in &p.per_mach {
        let list: Vec<String> = m
            .gates
            .iter()
            .filter(|g| g.verdict == "fail" || (g.verdict == "not_evaluated" && !matches!(g.name.as_str(), "grid_sensitivity" | "closure_sensitivity")))
            .map(|g| format!("{} {}", g.name, if g.verdict == "fail" { "fails" } else { "not evaluated" }))
            .collect();
        if !list.is_empty() {
            each.push(format!("M {}: {}", m.mach, list.join(", ")));
        }
    }
    let gates = if each.is_empty() { String::new() } else { format!("; {}", each.join("; ")) };
    Some(format!(
        "[IY-F548] the base drag of the table is the CFD base force ({}), \"{BASE_LABEL_CFD}\": a single run does not evaluate the grid and closure \
         sensitivity of the base force (grid_sensitivity and closure_sensitivity are not evaluated at any Mach number){gates}; the model base \
         (rans_base = \"model\", the default) is the base drag the flight model is built on",
        p.cause.as_deref().unwrap_or(CAUSE_CONFIGURED)
    ))
}

/// One line for the summary of a run: the label and the CFD base against the model base per Mach number.
pub fn summary(p: &BaseProvenance) -> String {
    let each: Vec<String> = p
        .per_mach
        .iter()
        .map(|m| match (m.cfd_base, m.relative_difference) {
            (Some(c), Some(d)) => format!("M {} {c:.4} ({:+.1} %)", m.mach, 100.0 * d),
            (Some(c), None) => format!("M {} {c:.4}", m.mach),
            _ => format!("M {} n/a", m.mach),
        })
        .collect();
    let what = if p.is_cfd() { "the base drag of the table, against the model base" } else { "cross-check against the model base" };
    format!("{}; {} ({what}): {}", p.label, p.crosscheck_label, each.join(", "))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_band_is_the_published_table_interpolated_in_mach_and_held_to_its_range() {
        // The rows themselves.
        for (m, lo, hi, ext) in LOVE_BAND {
            let b = love_band(m).unwrap();
            assert!((b.lo - lo).abs() < 1e-12 && (b.hi - hi).abs() < 1e-12, "{m}");
            assert_eq!(b.extrapolated, ext, "{m}");
            assert_eq!(ext, m > LOVE_FINNED_MACH_MAX, "{m}: the rows above the end of the finned-body curve are the extrapolated ones");
        }
        // Linear between the rows: M 2.0 between 1.832 and 2.375.
        let b = love_band(2.0).unwrap();
        let s = (2.0 - 1.832) / (2.375 - 1.832);
        assert!((b.lo - (0.145 + s * (0.1175 - 0.145))).abs() < 1e-12 && (b.hi - (0.240 + s * (0.158 - 0.240))).abs() < 1e-12 && !b.extrapolated);
        // Above the last row of the finned-body curve (Mach 2.718) the band leans on an extrapolated row: flagged between the
        // rows as well, also below Mach 3.0.
        let last_finned = LOVE_BAND[4].0; // Mach 2.718, the last row of the finned-body curve
        assert!(!love_band(2.7).unwrap().extrapolated && !love_band(last_finned).unwrap().extrapolated && !LOVE_BAND[4].3);
        assert!(love_band(2.72).unwrap().extrapolated && love_band(2.9).unwrap().extrapolated && love_band(3.05).unwrap().extrapolated);
        // Held to the range of the data, flagged; outside it, no band.
        assert_eq!(love_band(1.0), Some(Band { lo: 0.156, hi: 0.332, extrapolated: true }));
        assert_eq!(love_band(4.5), Some(Band { lo: 0.050, hi: 0.079, extrapolated: true }));
        assert!(love_band(0.99).is_none() && love_band(4.51).is_none() && love_band(0.8).is_none());
    }

    /// A surface file of a disk of radius 0.015 at x = 0.3 split into triangles with Cp `cp(x, y, z)`, a wall triangle in
    /// front of it and a quadrilateral fin face on the base plane outside the radius.
    fn vtk(cp: impl Fn([f64; 3]) -> f64) -> String {
        let mut pts: Vec<[f64; 3]> = vec![[0.3, 0.0, 0.0]];
        let n = 24;
        for k in 0..n {
            let t = std::f64::consts::PI * k as f64 / (n - 1) as f64;
            pts.push([0.3, 0.015 * t.sin(), 0.015 * t.cos()]);
        }
        let mut cells: Vec<Vec<usize>> = (1..n).map(|k| vec![0, k, k + 1]).collect();
        let w = pts.len();
        pts.extend([[0.29, 0.0, 0.015], [0.29, 0.015, 0.0], [0.3, 0.02, -0.001], [0.3, 0.04, -0.001], [0.3, 0.04, 0.001], [0.3, 0.02, 0.001]]);
        cells.push(vec![w, w + 1, 1]);
        cells.push(vec![w + 2, w + 3, w + 4, w + 5]);
        let mut s = format!("# vtk DataFile Version 3.0\nvtk output\nASCII\nDATASET UNSTRUCTURED_GRID\nPOINTS {} double\n", pts.len());
        for p in &pts {
            s += &format!("{}\t{}\t{}\t", p[0], p[1], p[2]);
        }
        let k: usize = cells.iter().map(|c| c.len() + 1).sum();
        s += &format!("\nCELLS {} {k}\n", cells.len());
        for c in &cells {
            s += &format!("{}\t{}\n", c.len(), c.iter().map(|i| i.to_string()).collect::<Vec<_>>().join("\t"));
        }
        s += &format!("CELL_TYPES {}\n", cells.len());
        for c in &cells {
            s += if c.len() == 3 { "5\n" } else { "9\n" };
        }
        s += &format!("POINT_DATA {}\nSCALARS Density double 1\nLOOKUP_TABLE default\n", pts.len());
        s += &"1\t".repeat(pts.len());
        s += "\nSCALARS Pressure_Coefficient double 1\nLOOKUP_TABLE default\n";
        for p in &pts {
            s += &format!("{}\t", cp(*p));
        }
        s += &format!("\nSCALARS Y_Plus double 1\nLOOKUP_TABLE default\n{}", "0.5\t".repeat(pts.len()));
        s
    }

    #[test]
    fn the_disk_pressure_is_the_area_mean_on_the_base_within_the_base_radius() {
        // A uniform Cp on the disk, another one on the wall and on the fin face: the mean is the disk value, as an absolute value.
        let t = vtk(|p| if p[0] < 0.2995 || (p[1] * p[1] + p[2] * p[2]).sqrt() > 0.0151 { 5.0 } else { -0.2853 });
        assert!((base_disk_cp(&t, 0.3, 0.015).unwrap() - 0.2853).abs() < 1e-12);
        // A Cp linear in y: the area mean over the half disk is the value at its centroid (4 r / 3 pi).
        let t = vtk(|p| -0.2 - 10.0 * p[1]);
        let want = 0.2 + 10.0 * 4.0 * 0.015 / (3.0 * std::f64::consts::PI);
        let got = base_disk_cp(&t, 0.3, 0.015).unwrap();
        assert!((got / want - 1.0).abs() < 0.01, "{got} {want}");
        // No disk, no field: why.
        assert!(base_disk_cp(&t, 0.5, 0.015).unwrap_err().contains("base disk"));
        assert!(base_disk_cp(&t.replace("Pressure_Coefficient", "Pressure"), 0.3, 0.015).unwrap_err().contains("Pressure_Coefficient"));
        assert!(base_disk_cp("# vtk\nnothing", 0.3, 0.015).is_err());
    }

    fn converged(case: &str) -> CaseState {
        CaseState { case: case.into(), class: Status::Converged, status: "converged", verdict: "converged" }
    }

    fn passing(mach: f64) -> MachFacts {
        MachFacts { mach, cases: vec![converged("m2.375_a00.00")], wake: WakeState::Applied, disk_cp: Ok(0.148), boattail: false }
    }

    #[test]
    fn the_state_of_a_case_is_what_cfd_cases_csv_writes_for_it() {
        use crate::case::{CaseResult, CaseSpec};
        use crate::convergence::Classification;
        // Converged, accepted without converging, limit cycle, stalled, failed: one case each at angle of attack 0.
        let result = |converged: bool, limit_cycle: bool, stalled: bool, class: Status| {
            let mut r: CaseResult = serde_json::from_value(serde_json::json!({
                "input_hash": "h", "mach": 2.0, "alpha_deg": 0.0, "coeffs": {"cn": 0.0, "ca": 0.3, "mom": 0.0}, "iterations": 400,
                "converged": converged, "residual_first": -1.0, "residual_last": -8.0, "wall_seconds": 1.0,
                "reference_peak": {"rho": -1.0, "nu": -4.0}, "limit_cycle": limit_cycle, "stalled": stalled
            }))
            .unwrap();
            r.convergence = Classification { status: class, ..Default::default() };
            r
        };
        let outcome = |beta: f64, r: Option<CaseResult>| CaseOutcome {
            spec: CaseSpec { mach: 2.0, alpha_deg: 0.0, beta_deg: beta, roll_hat: 0.0 },
            result: r,
            error: None,
            cached: false,
            warm: false,
            assessment: Classification { status: Status::Diverged, ..Default::default() },
        };
        let cases = vec![
            outcome(0.0, Some(result(true, false, false, Status::Converged))),
            outcome(2.0, Some(result(false, false, false, Status::Unfinished))),
            outcome(4.0, Some(result(false, true, false, Status::LimitCycle))),
            outcome(6.0, Some(result(false, true, true, Status::Stalled))),
            outcome(8.0, None),
        ];
        let dir = crate::test_tmp::TempDir::new("base_check_csv");
        let csv = dir.join("cfd_cases.csv");
        crate::runner::write_cases_csv(&csv, &cases, &[], crate::AlphaMode::Single).unwrap();
        let text = std::fs::read_to_string(&csv).unwrap();
        let mut lines = text.lines();
        let head: Vec<&str> = lines.next().unwrap().split(',').collect();
        let col = |name: &str| head.iter().position(|h| *h == name).unwrap();
        let rows: Vec<Vec<String>> = lines.map(|l| l.split(',').map(str::to_string).collect()).collect();
        assert_eq!(rows.len(), cases.len());
        let mut statuses = Vec::new();
        for (o, row) in cases.iter().zip(&rows) {
            let s = CaseState::of(o);
            assert_eq!(
                (s.status, s.verdict, s.class.name()),
                (row[col("status")].as_str(), row[col("rans_verdict")].as_str(), row[col("convergence")].as_str())
            );
            statuses.push(s.status);
        }
        assert_eq!(statuses, ["converged", "accepted", "unconverged", "unconverged", "failed"]);
    }

    fn verdicts(f: &MachFacts) -> Vec<String> {
        gates(f).0.iter().map(|g| format!("{} {}", g.name, g.verdict)).collect()
    }

    #[test]
    fn each_gate_fails_alone_and_the_two_sensitivities_are_never_evaluated() {
        let ok = passing(2.375);
        assert_eq!(
            verdicts(&ok),
            ["converged pass", "wake_refined pass", "love_band pass", "grid_sensitivity not_evaluated", "closure_sensitivity not_evaluated"]
        );
        // converged: a stalled case, an unfinished one, a failed one, a classification that disagrees with the verdict.
        for bad in [
            CaseState { case: "m2.375_a00.00".into(), class: Status::Stalled, status: "unconverged", verdict: "stalled" },
            CaseState { case: "m2.375_a00.00".into(), class: Status::Unfinished, status: "accepted", verdict: "not_converged" },
            CaseState { case: "m2.375_a00.00".into(), class: Status::Diverged, status: "failed", verdict: "" },
            CaseState { case: "m2.375_a00.00".into(), class: Status::Converged, status: "unconverged", verdict: "stalled" },
            // The class alone: kept as converged with a converged verdict, but classified unfinished or stalled.
            CaseState { case: "m2.375_a00.00".into(), class: Status::Unfinished, status: "converged", verdict: "converged" },
            CaseState { case: "m2.375_a00.00".into(), class: Status::Stalled, status: "converged", verdict: "converged" },
            // The status alone, and the verdict alone.
            CaseState { case: "m2.375_a00.00".into(), class: Status::Converged, status: "accepted", verdict: "converged" },
            CaseState { case: "m2.375_a00.00".into(), class: Status::Converged, status: "converged", verdict: "limit_cycle" },
        ] {
            let f = MachFacts { cases: vec![converged("m2.375_a00.00_b02.00"), bad.clone()], ..ok.clone() };
            let (g, _) = gates(&f);
            assert_eq!(verdicts(&f)[0], "converged fail", "{bad:?}");
            let d = g[0].detail.as_ref().unwrap();
            let verdict = if bad.verdict.is_empty() { "-" } else { bad.verdict };
            assert!(d.contains(&format!("class {}, status {}, rans_verdict {verdict}", bad.class.name(), bad.status)) && !d.contains("b02"), "{d}");
            assert_eq!(verdicts(&f)[1..3], verdicts(&ok)[1..3]);
        }
        assert_eq!(verdicts(&MachFacts { cases: vec![], ..ok.clone() })[0], "converged not_evaluated");
        // wake_refined: not requested, not applicable.
        for w in [WakeState::NotRequested, WakeState::NotApplicable("no base plane".into())] {
            let f = MachFacts { wake: w.clone(), ..ok.clone() };
            assert_eq!(verdicts(&f), [&verdicts(&ok)[..1], &["wake_refined fail".to_string()], &verdicts(&ok)[2..]].concat(), "{w:?}");
        }
        // love_band: above and below the band, unknown pressure, outside the Mach range, a boat-tail.
        for (cp, want) in [(0.2853, "love_band fail"), (0.10, "love_band fail")] {
            let f = MachFacts { disk_cp: Ok(cp), ..ok.clone() };
            assert_eq!(verdicts(&f)[2], want);
            assert_eq!(verdicts(&f)[..2], verdicts(&ok)[..2]);
        }
        let f = MachFacts { disk_cp: Err("no surface file".into()), ..ok.clone() };
        assert_eq!(verdicts(&f)[2], "love_band not_evaluated");
        let f = MachFacts { mach: 0.8, ..ok.clone() };
        assert_eq!(verdicts(&f)[2], "love_band n/a");
        let f = MachFacts { boattail: true, ..ok.clone() };
        assert_eq!(verdicts(&f)[2], "love_band n/a");
        assert!(gates(&f).1.is_none());
        // Above Mach 3.0 the detail says the band is an extrapolation.
        let hi = MachFacts { mach: 3.734, disk_cp: Ok(0.078), ..ok.clone() };
        let (g, b) = gates(&hi);
        assert!(g[2].verdict == "pass" && g[2].detail.as_ref().unwrap().contains("extrapolation") && b.unwrap().extrapolated);
    }

    #[test]
    fn the_record_carries_the_label_the_difference_and_the_warning_names_the_machs() {
        let a = crosscheck(&passing(2.375), 0.2, Some(0.235));
        assert!((a.relative_difference.unwrap() - 0.175).abs() < 1e-12 && a.wake_refinement == "applied" && a.love_band.is_some());
        let b = crosscheck(&MachFacts { mach: 1.293, wake: WakeState::NotRequested, disk_cp: Ok(0.369), ..passing(1.293) }, 0.25, Some(0.628));
        let none = crosscheck(&MachFacts { mach: 3.147, disk_cp: Err("x".into()), ..passing(3.147) }, 0.1, None);
        assert!(none.relative_difference.is_none() && none.disk_cp.is_none());
        // The model base: the default label, the CFD base as the cross-check value, no warning.
        let m = provenance(None, vec![b.clone(), a.clone()]);
        assert_eq!((m.source.as_str(), m.label.as_str(), m.crosscheck_label.as_str()), ("model", BASE_LABEL_MODEL, BASE_LABEL_CFD));
        assert!(cfd_base_warning(&m).is_none());
        assert!(
            summary(&m).starts_with("model base (default); CFD base: unqualified cross-check (cross-check against the model base): M 1.293 0.6280 (+151.2 %)")
        );
        // The CFD base: unqualified, with the warning naming the Mach numbers where a gate fails or is not evaluated.
        let c = provenance(Some(CAUSE_CONFIGURED), vec![b.clone(), a.clone(), none]);
        assert_eq!((c.source.as_str(), c.label.as_str()), ("cfd", BASE_LABEL_CFD));
        let w = cfd_base_warning(&c).unwrap();
        assert!(w.starts_with("[IY-F548] ") && w.contains("unqualified cross-check") && w.contains("M 1.293: wake_refined fails, love_band fails"), "{w}");
        assert!(w.contains("M 3.147: love_band not evaluated") && !w.contains("M 2.375:"), "{w}");
        assert!(summary(&c).contains("M 3.147 n/a"));
        // The CFD base of a history without the per-marker columns (the configuration may say "model"): the warning comes from
        // the record and names that cause, not rans_base = "cfd".
        let missing = provenance(Some(CAUSE_MARKERS_MISSING), vec![b, a]);
        let w = cfd_base_warning(&missing).unwrap();
        assert!(w.starts_with("[IY-F548] ") && w.contains("IY-F505") && !w.contains("(rans_base = \"cfd\")"), "{w}");
        assert!(cfd_base_warning(&c).unwrap().contains("(rans_base = \"cfd\")"));
        let j = serde_json::to_value(&c).unwrap();
        assert_eq!(j["per_mach"][0]["gates"].as_array().unwrap().len(), 5);
        assert_eq!(serde_json::from_value::<BaseProvenance>(j).unwrap(), c);
    }
}
