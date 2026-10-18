// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! The aerodynamic uncertainty table (`aero_uncertainty.csv`, [`aero::uncertainty`]) in the commands.
//!
//! * `dispersion` with `dispersion.monte_carlo.aero_uncertainty = "table"` reads it ([`load`]) and records it in
//!   `dispersion_summary.json` ([`json`]).
//! * `ignisyeet cfd-uncertainty GCI.json --out FILE` writes it from the `--json` output of `cfd-gci` ([`convert`], [`run`]).
//!
//! # From an uncertainty of `cfd-gci` to a standard deviation
//!
//! `cfd-gci` gives every quantity one uncertainty `U` of its finest level (`preferred_uncertainty` in the JSON): the larger of
//! the reported GCI of the three finest levels (the conservative rule of Oberkampf and Roy) and, with four or more levels, the
//! least-squares uncertainty of Eca and Hoekstra; where only one is computed, that one. `U` is read as an expanded uncertainty
//! with a coverage of about 95 % (k = 2: a bound of two standard deviations), whichever factor of safety `Fs` (3, or 1.25 for a
//! well-behaved sequence) produced it, so the standard deviation is `U / 2` ([`standard_deviation`], [`COVERAGE_FACTOR`]). The
//! factor of safety stays in the result and in the `source` of the rows. The iterative uncertainty of the finest level, where
//! `cfd-gci` has it, is added in quadrature: the two are magnitudes of independent errors.
//!
//! The three families of the table come from these quantities of the result, per Mach number:
//!
//! * `cn_rel` from `cna` (the normal-force slope at zero incidence; relative);
//! * `ca_rel` from `ca_cfd` (the axial force the table takes from CFD, one quantity per computed angle; relative);
//! * `xcp_abs` from `xcp_alpha0` and `xcp` (the centre of pressure at zero incidence and per computed angle; absolute, in
//!   metres).
//!
//! Where several quantities of a family have an uncertainty at a Mach number, the largest standard deviation is taken (an
//! envelope over the computed angles). A quantity that has neither a GCI nor a least-squares uncertainty (a gate failed) gives
//! nothing; a Mach number where one of the three families has none gets no row, and nothing is made up for it. The rows are the
//! ones based on the finest level: of a study of four or more levels, the finest triplet (the one that starts at the finest
//! level, which the table takes its values from; the least-squares uncertainty is that of the finest level too).

use crate::config::{self, Config};
use aero::uncertainty::{AeroUncertainty, Row, FILE_NAME};
use anyhow::{bail, Context, Result};
use serde_json::Value;
use std::path::{Path, PathBuf};

/// The coverage factor k: the uncertainty `U` of `cfd-gci` is read as an expanded uncertainty with a coverage of about 95 %, so it
/// is two standard deviations, whichever factor of safety produced it.
pub const COVERAGE_FACTOR: f64 = 2.0;

/// A reported GCI above this fraction of the value is not a resolved relative uncertainty.
const UNRESOLVED_GCI: f64 = 1.0;

/// A value of a relative family smaller than this (a coefficient) has no meaningful relative uncertainty.
const NEAR_ZERO: f64 = 1e-3;

/// A standard deviation of the centre of pressure above this fraction of the body length is implausible (a unit slip, a
/// centimetre written for a metre): at three standard deviations the centre of pressure would leave the body.
pub const XCP_PLAUSIBLE_FRACTION: f64 = 0.1;

// ---------------------------------------------------------------------------------------------------------------------
// The table in a study

/// The uncertainty table of a Monte Carlo study with `aero_uncertainty = "table"`: the file of
/// `dispersion.monte_carlo.aero_uncertainty_file` (relative to the configuration file), else `aero_uncertainty.csv`
/// beside the aero table (the directory of `aero.table`, or the output directory).
pub fn path(cfg: &Config) -> PathBuf {
    if let Some(f) = &cfg.dispersion.monte_carlo.aero_uncertainty_file {
        return cfg.resolve(f);
    }
    let beside = match (cfg.aero.method, cfg.aero.table.as_deref()) {
        (config::AeroMethod::Table, Some(t)) => cfg.resolve(t).parent().map(Path::to_path_buf).unwrap_or_default(),
        _ => cfg.out_dir(),
    };
    beside.join(FILE_NAME)
}

/// The uncertainty table a table-mode study reads, and where it came from.
pub struct Loaded {
    pub table: AeroUncertainty,
    pub path: PathBuf,
}

/// Reads the uncertainty table when the configured study needs it (Monte Carlo with `aero_uncertainty = "table"`); the file
/// is required then.
pub fn load(cfg: &Config) -> Result<Option<Loaded>> {
    if cfg.dispersion.mode != sim::DispersionMode::MonteCarlo || cfg.dispersion.monte_carlo.aero_uncertainty != sim::AeroUncertaintyMode::Table {
        return Ok(None);
    }
    let path = path(cfg);
    if !path.is_file() {
        bail!(
            "[IY-O062] dispersion.monte_carlo.aero_uncertainty = \"table\" needs the uncertainty table, but {} does not exist (it is read from beside the aero table or from dispersion.monte_carlo.aero_uncertainty_file; write it by hand or with `ignisyeet cfd-uncertainty`)",
            path.display()
        );
    }
    Ok(Some(Loaded { table: AeroUncertainty::load(&path)?, path }))
}

/// Warnings of a study that uses the table: the scalar sigmas that are not used any more (when they differ from their
/// defaults) and a standard deviation of the centre of pressure that is large against the body (`length` [m]).
pub fn warnings(cfg: &Config, loaded: &Loaded, length: f64) -> Vec<String> {
    let (mc, default) = (&cfg.dispersion.monte_carlo, sim::MonteCarloConfig::default());
    let mut w = Vec::new();
    let mut unused = Vec::new();
    if mc.cn_scale != default.cn_scale {
        unused.push(format!("cn_scale = {}", mc.cn_scale));
    }
    if mc.ca_scale != default.ca_scale {
        unused.push(format!("ca_scale = {}", mc.ca_scale));
    }
    if !unused.is_empty() {
        w.push(format!(
            "[IY-O560] dispersion.monte_carlo.{} {} not used with aero_uncertainty = \"table\": the spread of the normal-force and axial families comes from the sigmas of {}",
            unused.join(" and dispersion.monte_carlo."),
            if unused.len() == 1 { "is" } else { "are" },
            loaded.path.display()
        ));
    }
    let largest = loaded.table.rows().iter().map(|r| r.xcp_abs).fold(0.0, f64::max);
    if length.is_finite() && length > 0.0 && largest > XCP_PLAUSIBLE_FRACTION * length {
        w.push(format!(
            "[IY-O561] the standard deviation of the centre of pressure in {} reaches {largest} m, more than {:.0} % of the body length {length} m: check the unit (metres) of xcp_abs; the centre of pressure is not kept inside the body",
            loaded.path.display(),
            100.0 * XCP_PLAUSIBLE_FRACTION
        ));
    }
    w
}

/// What `dispersion_meta.json` records: the wind grid flies the nominal aerodynamics, whatever `aero_uncertainty` says.
pub fn json_wind_grid() -> Value {
    serde_json::json!({ "mode": "none", "note": "the wind grid flies the nominal aerodynamics" })
}

/// What `dispersion_summary.json` records of the source of the aerodynamic uncertainty. `table_hash` is the `source_hash` of
/// the aero table the study flew: the uncertainty table is kept in step with it by hand, so both are recorded.
pub fn json(cfg: &Config, loaded: Option<&Loaded>, table_hash: &str) -> Value {
    let mc = &cfg.dispersion.monte_carlo;
    match loaded {
        None => serde_json::json!({ "mode": "scalar", "cn_scale": mc.cn_scale, "ca_scale": mc.ca_scale }),
        Some(l) => serde_json::json!({
            "mode": "table",
            "file": l.path.display().to_string(),
            "hash": l.table.hash_hex(),
            "aero_table_source_hash": table_hash,
            "mach_correlation": 1.0,
            "sigma": l.table.rows(),
        }),
    }
}

// ---------------------------------------------------------------------------------------------------------------------
// The converter

/// The three families of the table.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Family {
    Cn,
    Ca,
    Xcp,
}

impl Family {
    fn of(quantity: &str) -> Option<Self> {
        match quantity {
            "cna" => Some(Self::Cn),
            "ca_cfd" => Some(Self::Ca),
            "xcp" | "xcp_alpha0" => Some(Self::Xcp),
            _ => None,
        }
    }

    fn column(self) -> &'static str {
        match self {
            Self::Cn => "cn_rel",
            Self::Ca => "ca_rel",
            Self::Xcp => "xcp_abs",
        }
    }

    fn short(self) -> &'static str {
        match self {
            Self::Cn => "cn",
            Self::Ca => "ca",
            Self::Xcp => "xcp",
        }
    }

    fn quantities(self) -> &'static str {
        match self {
            Self::Cn => "cna",
            Self::Ca => "ca_cfd",
            Self::Xcp => "xcp_alpha0 or xcp",
        }
    }
}

/// The standard deviation of one family at one Mach number and what it was taken from.
#[derive(Debug, Clone, PartialEq)]
pub struct FamilyValue {
    pub sigma: f64,
    /// Quantities that gave a value at this Mach number (the value is the largest of them).
    pub used: usize,
    /// The factor of safety of the uncertainty of the row the value comes from, when the result records it.
    pub fs: Option<f64>,
    /// The row's uncertainty is the least-squares estimate (not the GCI of the finest triplet).
    pub least_squares: bool,
    pub triplet: String,
}

/// A Mach number that got no row: why, per family that had no value, and the values the other families did have.
#[derive(Debug, Clone, PartialEq)]
pub struct Missing {
    pub mach: f64,
    pub reasons: Vec<(String, String)>,
    pub available: Vec<(String, f64)>,
}

/// The result of the conversion.
#[derive(Debug, Clone, PartialEq)]
pub struct Conversion {
    pub rows: Vec<Row>,
    pub missing: Vec<Missing>,
    /// Rows whose relative standard deviation rests on an unresolved relative uncertainty or on a value near zero
    /// (`IY-O562`) and rows that rest on a poor least-squares fit (`IY-O563`).
    pub warnings: Vec<String>,
    /// Mach numbers in the result with at least one quantity of the three families.
    pub machs: usize,
}

fn f64_of(v: &Value, key: &str) -> Option<f64> {
    v.get(key).and_then(Value::as_f64).filter(|x| x.is_finite())
}

/// The gate of a result text `not computed: G4 iterative: ...` as `not computed (G4 iterative)`; any other text as it is.
fn short_reason(result: &str) -> String {
    match result.strip_prefix("not computed: ") {
        Some(rest) => format!("not computed ({})", rest.split(": ").next().unwrap_or(rest).split(" (").next().unwrap_or(rest).trim()),
        None => result.trim().to_string(),
    }
}

/// The standard deviation that goes with an expanded uncertainty `u` of the finest level: `u / 2` (coverage factor k = 2), for every
/// factor of safety.
pub fn standard_deviation(u: f64) -> f64 {
    u / COVERAGE_FACTOR
}

/// The uncertainty `cfd-gci` reports for the finest level of a row: its absolute value, factor of safety and estimator.
struct Estimate {
    u_abs: f64,
    fs: Option<f64>,
    least_squares: bool,
    poor_fit: bool,
    poor_fit_factor: Option<f64>,
}

/// The `preferred_uncertainty` of a row (the larger of the GCI of the finest triplet and the least-squares uncertainty, whichever
/// is computed); None where neither is.
fn estimate_of(r: &Value) -> Option<Estimate> {
    match r.get("preferred_uncertainty") {
        Some(p) if p.is_object() => Some(Estimate {
            u_abs: f64_of(p, "abs").filter(|u| *u >= 0.0)?,
            fs: f64_of(p, "fs"),
            least_squares: p.get("source").and_then(Value::as_str) == Some("least_squares"),
            poor_fit: p.get("poor_fit").and_then(Value::as_bool) == Some(true),
            poor_fit_factor: f64_of(p, "poor_fit_factor"),
        }),
        Some(_) => None,
        // A result that has the GCI only (no `preferred_uncertainty` field): the GCI of the finest triplet, where it is computed,
        // with the factor of safety of the ratio basis whose GCI is the reported one.
        None if r.get("computed").and_then(Value::as_bool) == Some(true) => {
            let gci = f64_of(r, "gci_fine")?;
            let fs = ["nominal", "measured"]
                .iter()
                .filter_map(|b| r.get(*b))
                .filter_map(|b| Some((f64_of(b, "gci_fine")?, f64_of(b, "fs")?)))
                .max_by(|a, b| a.0.total_cmp(&b.0))
                .map(|x| x.1);
            Some(Estimate {
                u_abs: f64_of(r, "gci_fine_abs").unwrap_or_else(|| gci * first_value(r).unwrap_or(0.0).abs()),
                fs,
                least_squares: false,
                poor_fit: false,
                poor_fit_factor: None,
            })
        }
        None => None,
    }
}

/// The finest-level value of a row.
fn first_value(r: &Value) -> Option<f64> {
    r.get("values").and_then(Value::as_array).and_then(|v| v.first()).and_then(Value::as_f64).filter(|x| x.is_finite())
}

/// The standard deviation a row gives its family, with the estimate it rests on, or why it gives none.
fn row_value(r: &Value, family: Family) -> Result<(f64, Estimate), String> {
    let quantity = r.get("quantity").and_then(Value::as_str).unwrap_or(family.quantities());
    let Some(est) = estimate_of(r) else {
        let gci = short_reason(r.get("result").and_then(Value::as_str).unwrap_or("not computed"));
        return Err(match r.get("ls_result").and_then(Value::as_str) {
            Some(ls) if ls != "computed" => format!("{quantity} {gci}; least squares {}", short_reason(ls)),
            _ => format!("{quantity} {gci}"),
        });
    };
    let f1 = first_value(r).unwrap_or(0.0);
    let iter = r.get("iterative_uncertainty").and_then(Value::as_array).and_then(|v| v.first()).and_then(Value::as_f64).filter(|x| x.is_finite() && *x >= 0.0);
    let (disc, iter) = match family {
        Family::Xcp => (standard_deviation(est.u_abs), iter.unwrap_or(0.0)),
        _ if f1 == 0.0 => return Err(format!("{quantity} has an uncertainty but no relative one (its value is zero)")),
        _ => (standard_deviation(est.u_abs) / f1.abs(), iter.map_or(0.0, |u| u / f1.abs())),
    };
    let sigma = disc.hypot(iter);
    if sigma.is_finite() && sigma >= 0.0 {
        Ok((sigma, est))
    } else {
        Err(format!("{quantity} has no finite uncertainty"))
    }
}

/// Why the relative standard deviation of a used row is not a resolved relative uncertainty, if it is not: the uncertainty is
/// above the value (or `cfd-gci` flagged it as not resolved), or the value is near zero.
fn unresolved(r: &Value, est: &Estimate) -> Option<String> {
    let f1 = first_value(r)?;
    let fraction = est.u_abs / f1.abs();
    let flagged = ["flags", "ls_flags"]
        .iter()
        .filter_map(|k| r.get(*k).and_then(Value::as_array))
        .flatten()
        .filter_map(Value::as_str)
        .any(|s| s.contains("not resolved"));
    if flagged || fraction > UNRESOLVED_GCI {
        Some(format!("its reported uncertainty is {:.0} % of the value {f1:.4}", 100.0 * fraction))
    } else if f1.abs() < NEAR_ZERO {
        Some(format!("the value {f1:e} is near zero"))
    } else {
        None
    }
}

/// Reads the `--json` output of `cfd-gci` and builds the rows of the uncertainty table: one per Mach number at which all
/// three families have an uncertainty.
pub fn convert(gci: &Value) -> Result<Conversion> {
    let results = gci
        .get("results")
        .and_then(Value::as_array)
        .with_context(|| "[IY-O060] cfd-uncertainty: the input has no `results` list: it is not the --json output of `ignisyeet cfd-gci`")?;
    // The levels are finest first; the table takes its values from the finest one, so only the triplets that start there count.
    let finest = results
        .iter()
        .filter_map(|r| r.get("size_factors").and_then(Value::as_array).and_then(|s| s.first()).and_then(Value::as_f64))
        .fold(f64::INFINITY, f64::min);
    let on_finest = |r: &Value| match r.get("size_factors").and_then(Value::as_array).and_then(|s| s.first()).and_then(Value::as_f64) {
        Some(sf) => (sf - finest).abs() <= 1e-12 * finest.max(1.0),
        None => true,
    };
    let mach_key = |m: f64| (m * 1e6).round() as i64;
    let mut machs: std::collections::BTreeMap<i64, (f64, std::collections::BTreeMap<Family, Vec<&Value>>)> = std::collections::BTreeMap::new();
    for r in results.iter().filter(|r| on_finest(r)) {
        let (Some(family), Some(mach)) = (r.get("quantity").and_then(Value::as_str).and_then(Family::of), f64_of(r, "mach")) else { continue };
        machs.entry(mach_key(mach)).or_insert_with(|| (mach, Default::default())).1.entry(family).or_default().push(r);
    }
    let mut rows = Vec::new();
    let mut missing = Vec::new();
    let mut warnings = Vec::new();
    let machs_seen = machs.len();
    for (mach, families) in machs.into_values() {
        let mut got: Vec<(Family, FamilyValue)> = Vec::new();
        let mut reasons: Vec<(String, String)> = Vec::new();
        for family in [Family::Cn, Family::Ca, Family::Xcp] {
            let candidates = families.get(&family).map(Vec::as_slice).unwrap_or_default();
            let mut usable: Vec<(f64, Estimate, &Value)> = Vec::new();
            let mut first_reason = None;
            for r in candidates {
                match row_value(r, family) {
                    Ok((sigma, est)) => usable.push((sigma, est, *r)),
                    Err(why) => {
                        first_reason.get_or_insert(why);
                    }
                }
            }
            match usable.iter().max_by(|a, b| a.0.total_cmp(&b.0)) {
                Some((sigma, est, r)) => {
                    let quantity = r.get("quantity").and_then(Value::as_str).unwrap_or(family.quantities());
                    if family != Family::Xcp {
                        if let Some(why) = unresolved(r, est) {
                            warnings.push(format!(
                                "[IY-O562] Mach {mach}: {} = {sigma:.3} from {quantity}, {why}, so the relative uncertainty is not resolved there; the row keeps this value, edit it if it is not what you want",
                                family.column()
                            ));
                        }
                    }
                    if est.poor_fit {
                        let factor = est.poor_fit_factor.map_or(String::new(), |f| {
                            format!(" (the uncertainty is {f:.1} times the error estimate and the scatter, in place of the factor of safety)")
                        });
                        warnings.push(format!(
                            "[IY-O563] Mach {mach}: {} from {quantity} rests on a poor least-squares fit, sigma of the fit not below the mean change between the levels{factor}; the row is written, check the fit in the cfd-gci result",
                            family.column()
                        ));
                    }
                    got.push((
                        family,
                        FamilyValue {
                            sigma: *sigma,
                            used: usable.len(),
                            fs: est.fs,
                            least_squares: est.least_squares,
                            triplet: r.get("triplet").and_then(Value::as_str).unwrap_or("").to_string(),
                        },
                    ));
                }
                None => {
                    let why = first_reason.unwrap_or_else(|| format!("{} is not in the result", family.quantities()));
                    reasons.push((family.column().to_string(), why));
                }
            }
        }
        if reasons.is_empty() {
            let v = |f: Family| got.iter().find(|g| g.0 == f).map(|g| &g.1).unwrap();
            let safety: Vec<String> = [Family::Cn, Family::Ca, Family::Xcp].iter().filter_map(|&f| v(f).fs.map(|x| format!("{}={x}", f.short()))).collect();
            let by_ls: Vec<&str> = [Family::Cn, Family::Ca, Family::Xcp].iter().filter(|&&f| v(f).least_squares).map(|f| f.short()).collect();
            let mut source = String::from("numerical (cfd-gci");
            if !v(Family::Cn).triplet.is_empty() {
                source += &format!(" {}", v(Family::Cn).triplet);
            }
            if !safety.is_empty() {
                source += &format!("; Fs {}", safety.join(" "));
            }
            if !by_ls.is_empty() {
                source += &format!("; least squares {}", by_ls.join(" "));
            }
            source.push(')');
            rows.push(Row { mach, cn_rel: v(Family::Cn).sigma, ca_rel: v(Family::Ca).sigma, xcp_abs: v(Family::Xcp).sigma, source });
        } else {
            let available = got.iter().map(|(f, v)| (f.column().to_string(), v.sigma)).collect();
            missing.push(Missing { mach, reasons, available });
        }
    }
    Ok(Conversion { rows, missing, warnings, machs: machs_seen })
}

/// `ignisyeet cfd-uncertainty GCI.json --out FILE`. Returns the message of exit status 3 when a Mach number has no row.
pub fn run(input: &Path, out: &Path) -> Result<Option<String>> {
    let text = std::fs::read_to_string(input)
        .with_context(|| format!("[IY-O060] cfd-uncertainty: cannot read {} (the --json output of `ignisyeet cfd-gci`)", input.display()))?;
    let gci: Value = serde_json::from_str(&text).with_context(|| format!("[IY-O060] cfd-uncertainty: {} is not valid JSON", input.display()))?;
    let c = convert(&gci)?;
    let quiet = crate::ui::ui().mode == crate::ui::Mode::Quiet;
    if !quiet {
        println!("Aero uncertainty from {} ({} Mach numbers with a normal-force, axial or centre-of-pressure quantity)", input.display(), c.machs);
        println!("  standard deviation = U / {COVERAGE_FACTOR}, U the uncertainty that cfd-gci prefers (the larger of the GCI and the least-squares uncertainty) read as an expanded uncertainty of about 95 %,");
        println!("  with the iterative uncertainty of the finest level added in quadrature; the largest over the quantities of a Mach number; a Mach number where a family has none gets no row");
        if !c.rows.is_empty() {
            println!("  {:>8}  {:>10}  {:>10}  {:>12}  source", "mach", "cn_rel", "ca_rel", "xcp_abs [m]");
        }
        for r in &c.rows {
            println!("  {:>8}  {:>10.4}  {:>10.4}  {:>12.5}  {}", r.mach, r.cn_rel, r.ca_rel, r.xcp_abs, r.source);
        }
    }
    if !c.missing.is_empty() && !quiet {
        println!("Mach numbers without a row ({}):", c.missing.len());
        for m in &c.missing {
            let none = m.reasons.iter().map(|(col, why)| format!("{col}: {why}")).collect::<Vec<_>>().join("; ");
            let have = m.available.iter().map(|(col, x)| format!("{col} {x:.5}")).collect::<Vec<_>>().join(", ");
            println!("  {}: {none}{}", m.mach, if have.is_empty() { String::new() } else { format!(" (computed: {have})") });
        }
    }
    crate::print_warnings(&c.warnings);
    if c.rows.is_empty() {
        return Ok(Some(format!(
            "[IY-O061] cfd-uncertainty: no Mach number has all of cn_rel, ca_rel and xcp_abs computed ({} of {} without a row), so {} was not written",
            c.missing.len(),
            c.machs,
            out.display()
        )));
    }
    let table = AeroUncertainty::new(c.rows.clone())?;
    crate::outfile::write(out, table.to_csv())?;
    crate::ui::ui().record(out);
    if quiet {
        println!("{}", out.display());
    } else {
        println!("wrote {} ({} rows, hash {})", out.display(), c.rows.len(), table.hash_hex());
    }
    Ok((!c.missing.is_empty()).then(|| {
        format!(
            "[IY-O061] cfd-uncertainty: {} of {} Mach numbers have no row (a family was not computed there); the standard deviations between the rows are interpolated and beyond them held",
            c.missing.len(),
            c.machs
        )
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_tmp::TempDir;
    use serde_json::json;

    /// A result row of `cfd-gci --json` as the command writes it (the fields the conversion reads).
    #[allow(clippy::too_many_arguments)]
    fn row(quantity: &str, mach: f64, alpha: Option<f64>, computed: bool, gci: f64, f1: f64, iter: f64, fs: f64, sizes: [f64; 3], triplet: &str) -> Value {
        let mut r = json!({
            "quantity": quantity,
            "mach": mach,
            "alpha_deg": alpha,
            "computed": computed,
            "triplet": triplet,
            "size_factors": sizes,
            "values": [f1, f1 * 1.01, f1 * 1.03],
            "iterative_uncertainty": [iter, iter, iter],
            "result": if computed { "computed".to_string() } else { "not computed: G4 iterative: iterative error not negligible: the uncertainty of level 1 is 2e-5".to_string() },
        });
        if computed {
            r["gci_fine"] = gci.into();
            r["gci_fine_abs"] = (gci * f1.abs()).into();
            r["nominal"] = json!({ "fs": fs, "gci_fine": gci * 0.9 });
            r["measured"] = json!({ "fs": fs, "gci_fine": gci });
            r["preferred_uncertainty"] =
                json!({ "source": "gci", "percent": 100.0 * gci, "abs": gci * f1.abs(), "fs": fs, "poor_fit": false, "poor_fit_factor": null });
        } else {
            r["gci_fine"] = Value::Null;
            r["gci_fine_abs"] = Value::Null;
            r["preferred_uncertainty"] = Value::Null;
        }
        r
    }

    const S3: [f64; 3] = [0.5, 0.65, 0.85];

    fn study(rows: Vec<Value>) -> Value {
        json!({ "tool": "ignisyeet cfd-gci", "results": rows })
    }

    #[test]
    fn a_mach_number_with_all_three_families_gets_the_half_gci_with_the_iterative_uncertainty_in_quadrature() {
        let g = study(vec![
            row("cna", 2.0, None, true, 0.04, 3.0, 3e-4, 3.0, S3, "L1-L3"),
            // two angles: the larger standard deviation counts
            row("ca_cfd", 2.0, Some(0.0), true, 0.02, 0.1, 1e-4, 3.0, S3, "L1-L3"),
            row("ca_cfd", 2.0, Some(4.0), true, 0.06, 0.12, 6e-4, 3.0, S3, "L1-L3"),
            // the centre of pressure at zero incidence and at an angle, in metres
            row("xcp_alpha0", 2.0, None, true, 0.01, 0.4, 1e-4, 1.25, S3, "L1-L3"),
            row("xcp", 2.0, Some(4.0), true, 0.02, 0.4, 2e-4, 1.25, S3, "L1-L3"),
            // other quantities are not part of the table
            row("cn", 2.0, Some(4.0), true, 0.5, 0.2, 1e-4, 3.0, S3, "L1-L3"),
        ]);
        let c = convert(&g).unwrap();
        assert_eq!((c.machs, c.rows.len(), c.missing.len()), (1, 1, 0));
        let r = &c.rows[0];
        assert_eq!(r.mach, 2.0);
        assert!((r.cn_rel - (0.02f64).hypot(3e-4 / 3.0)).abs() < 1e-15, "{}", r.cn_rel);
        assert!((r.ca_rel - (0.03f64).hypot(6e-4 / 0.12)).abs() < 1e-15, "{}", r.ca_rel);
        // xcp (factor of safety 1.25, which does not enter): U = GCI x |f1| = 0.008 m for the angle, sigma = U / 2 = 0.004 m, plus its iterative 2e-4 m
        assert!((r.xcp_abs - (0.004f64).hypot(2e-4)).abs() < 1e-15, "{}", r.xcp_abs);
        assert_eq!(r.source, "numerical (cfd-gci L1-L3; Fs cn=3 ca=3 xcp=1.25)");
        // the rows are a valid table
        AeroUncertainty::new(c.rows).unwrap();
    }

    #[test]
    fn without_an_iterative_uncertainty_the_sigma_is_half_the_gci() {
        let mut g = study(vec![
            row("cna", 1.0, None, true, 0.08, 2.5, 0.0, 3.0, S3, "L1-L3"),
            row("ca_cfd", 1.0, Some(0.0), true, 0.1, 0.2, 0.0, 3.0, S3, "L1-L3"),
            row("xcp_alpha0", 1.0, None, true, 0.05, 0.3, 0.0, 3.0, S3, "L1-L3"),
        ]);
        for r in g["results"].as_array_mut().unwrap() {
            r.as_object_mut().unwrap().remove("iterative_uncertainty");
        }
        let r = convert(&g).unwrap().rows.remove(0);
        assert!((r.cn_rel - 0.04).abs() < 1e-15 && (r.ca_rel - 0.05).abs() < 1e-15 && (r.xcp_abs - 0.05 * 0.3 / 2.0).abs() < 1e-15, "{r:?}");
    }

    #[test]
    fn a_mach_number_where_a_family_was_not_computed_has_no_row_and_the_reason_is_kept() {
        let g = study(vec![
            // Mach 1: complete
            row("cna", 1.0, None, true, 0.04, 3.0, 0.0, 3.0, S3, "L1-L3"),
            row("ca_cfd", 1.0, Some(0.0), true, 0.04, 0.1, 0.0, 3.0, S3, "L1-L3"),
            row("xcp_alpha0", 1.0, None, true, 0.04, 0.4, 0.0, 3.0, S3, "L1-L3"),
            // Mach 2: the axial force failed a gate, the slope has no row at all, the centre of pressure was computed
            row("ca_cfd", 2.0, Some(0.0), false, 0.0, 0.1, 0.0, 3.0, S3, "L1-L3"),
            row("xcp_alpha0", 2.0, None, true, 0.05, 0.4, 0.0, 3.0, S3, "L1-L3"),
            // Mach 3: only a failed centre of pressure
            row("xcp", 3.0, Some(4.0), false, 0.0, 0.4, 0.0, 3.0, S3, "L1-L3"),
        ]);
        let c = convert(&g).unwrap();
        assert_eq!((c.machs, c.rows.iter().map(|r| r.mach).collect::<Vec<_>>()), (3, vec![1.0]));
        assert_eq!(c.missing.iter().map(|m| m.mach).collect::<Vec<_>>(), vec![2.0, 3.0]);
        let m2 = &c.missing[0];
        assert_eq!(
            m2.reasons,
            vec![("cn_rel".to_string(), "cna is not in the result".to_string()), ("ca_rel".to_string(), "ca_cfd not computed (G4 iterative)".to_string())]
        );
        assert_eq!(m2.available.len(), 1);
        assert_eq!(m2.available[0].0, "xcp_abs");
        assert!((m2.available[0].1 - 0.05 * 0.4 / 2.0).abs() < 1e-15);
        assert_eq!(c.missing[1].reasons.len(), 3);
        assert!(c.missing[1].available.is_empty());
    }

    #[test]
    fn of_four_levels_only_the_finest_triplet_counts() {
        let fine = [0.5, 0.65, 0.85];
        let coarse = [0.65, 0.85, 1.1];
        let g = study(vec![
            row("cna", 1.0, None, true, 0.04, 3.0, 0.0, 3.0, fine, "L1-L3"),
            row("cna", 1.0, None, true, 0.90, 3.0, 0.0, 3.0, coarse, "L2-L4"),
            row("ca_cfd", 1.0, Some(0.0), true, 0.04, 0.1, 0.0, 3.0, fine, "L1-L3"),
            row("xcp_alpha0", 1.0, None, true, 0.04, 0.4, 0.0, 3.0, fine, "L1-L3"),
            // a quantity that is computed on the coarser triplet only does not help
            row("xcp", 1.0, Some(4.0), true, 0.90, 0.4, 0.0, 3.0, coarse, "L2-L4"),
        ]);
        let c = convert(&g).unwrap();
        assert_eq!(c.rows.len(), 1);
        assert!((c.rows[0].cn_rel - 0.02).abs() < 1e-15, "{}", c.rows[0].cn_rel);
        assert!((c.rows[0].xcp_abs - 0.04 * 0.4 / 2.0).abs() < 1e-15);
        assert!(c.rows[0].source.contains("L1-L3"));
    }

    #[test]
    fn the_rows_are_in_increasing_mach_order() {
        let mut v = Vec::new();
        for m in [3.0, 0.8, 1.5] {
            v.push(row("cna", m, None, true, 0.04, 3.0, 0.0, 3.0, S3, "L1-L3"));
            v.push(row("ca_cfd", m, Some(0.0), true, 0.04, 0.1, 0.0, 3.0, S3, "L1-L3"));
            v.push(row("xcp_alpha0", m, None, true, 0.04, 0.4, 0.0, 3.0, S3, "L1-L3"));
        }
        let c = convert(&study(v)).unwrap();
        assert_eq!(c.rows.iter().map(|r| r.mach).collect::<Vec<_>>(), vec![0.8, 1.5, 3.0]);
    }

    #[test]
    fn an_input_that_is_not_the_json_of_cfd_gci_is_iy_o060() {
        assert!(convert(&json!({ "levels": [] })).unwrap_err().to_string().contains("[IY-O060]"));
        let td = TempDir::new("unc_bad_input");
        let out = td.join("u.csv");
        let e = run(&td.join("missing.json"), &out).unwrap_err().to_string();
        assert!(e.contains("[IY-O060]") && e.contains("cannot read"), "{e}");
        std::fs::write(td.join("x.json"), "not json").unwrap();
        assert!(run(&td.join("x.json"), &out).unwrap_err().to_string().contains("[IY-O060]"));
        assert!(!out.exists());
    }

    fn write_study(td: &TempDir, name: &str, g: &Value) -> PathBuf {
        let p = td.join(name);
        std::fs::write(&p, serde_json::to_string_pretty(g).unwrap()).unwrap();
        p
    }

    #[test]
    fn the_command_writes_the_file_the_loader_reads_and_exits_3_for_a_missing_mach_number() {
        let td = TempDir::new("unc_run");
        let full = |m: f64| {
            vec![
                row("cna", m, None, true, 0.04, 3.0, 0.0, 3.0, S3, "L1-L3"),
                row("ca_cfd", m, Some(0.0), true, 0.06, 0.1, 0.0, 3.0, S3, "L1-L3"),
                row("xcp_alpha0", m, None, true, 0.02, 0.4, 0.0, 1.25, S3, "L1-L3"),
            ]
        };
        // every Mach number complete: exit status 0
        let mut v = full(0.8);
        v.extend(full(2.0));
        let input = write_study(&td, "full.json", &study(v.clone()));
        let out = td.join("aero_uncertainty.csv");
        assert_eq!(run(&input, &out).unwrap(), None);
        let u = AeroUncertainty::load(&out).unwrap();
        assert_eq!(u.rows().len(), 2);
        assert!((u.at(0.8).cn_rel - 0.02).abs() < 1e-15 && (u.at(2.0).ca_rel - 0.03).abs() < 1e-15 && (u.at(2.0).xcp_abs - 0.004).abs() < 1e-15);
        assert!(u.rows()[0].source.starts_with("numerical (cfd-gci L1-L3;"));
        // a third Mach number without the axial force: the file has the two rows, the exit status is 3
        v.push(row("cna", 3.0, None, true, 0.04, 3.0, 0.0, 3.0, S3, "L1-L3"));
        v.push(row("ca_cfd", 3.0, Some(0.0), false, 0.0, 0.1, 0.0, 3.0, S3, "L1-L3"));
        v.push(row("xcp_alpha0", 3.0, None, true, 0.02, 0.4, 0.0, 3.0, S3, "L1-L3"));
        let input = write_study(&td, "partial.json", &study(v));
        let out2 = td.join("partial.csv");
        let why = run(&input, &out2).unwrap().expect("a Mach number has no row");
        assert!(why.starts_with("[IY-O061]") && why.contains("1 of 3 Mach numbers have no row"), "{why}");
        assert_eq!(AeroUncertainty::load(&out2).unwrap().rows().len(), 2);
    }

    #[test]
    fn with_no_complete_mach_number_nothing_is_written_and_an_old_file_stays() {
        let td = TempDir::new("unc_none");
        let input = write_study(
            &td,
            "none.json",
            &study(vec![row("xcp_alpha0", 2.35, None, true, 0.02, 0.4, 0.0, 3.0, S3, "L1-L3"), row("cna", 2.35, None, false, 0.0, 3.0, 0.0, 3.0, S3, "L1-L3")]),
        );
        let out = td.join("aero_uncertainty.csv");
        std::fs::write(&out, "old").unwrap();
        let why = run(&input, &out).unwrap().expect("no row");
        assert!(why.starts_with("[IY-O061]") && why.contains("was not written"), "{why}");
        assert_eq!(std::fs::read_to_string(&out).unwrap(), "old");
    }

    #[test]
    fn an_unresolved_relative_gci_or_a_value_near_zero_is_warned_about_and_kept() {
        let all = |ca: Value, cn: Value| vec![cn, ca, row("xcp_alpha0", 0.3, None, true, 0.02, 0.4, 0.0, 3.0, S3, "L1-L3")];
        // a GCI of 400 % of the value: the row is written with its value, and the warning names the Mach number and the column
        let c = convert(&study(all(
            row("ca_cfd", 0.3, Some(0.0), true, 4.0, 0.03, 0.0, 3.0, S3, "L1-L3"),
            row("cna", 0.3, None, true, 0.04, 3.0, 0.0, 3.0, S3, "L1-L3"),
        )))
        .unwrap();
        assert_eq!(c.rows.len(), 1);
        assert!((c.rows[0].ca_rel - 2.0).abs() < 1e-15, "the value is not changed: {}", c.rows[0].ca_rel);
        assert_eq!(c.warnings.len(), 1, "{:?}", c.warnings);
        let w = &c.warnings[0];
        assert!(w.starts_with("[IY-O562] Mach 0.3: ca_rel = 2.000 from ca_cfd, its reported uncertainty is 400 % of the value 0.0300"), "{w}");
        // the flag of cfd-gci alone is enough
        let mut flagged = row("ca_cfd", 0.3, Some(0.0), true, 0.5, 0.2, 0.0, 3.0, S3, "L1-L3");
        flagged["flags"] = json!(["GCI above 100 % of f1: not resolved"]);
        let c = convert(&study(all(flagged, row("cna", 0.3, None, true, 0.04, 3.0, 0.0, 3.0, S3, "L1-L3")))).unwrap();
        assert!(c.warnings.len() == 1 && c.warnings[0].contains("ca_rel = 0.250"), "{:?}", c.warnings);
        // a small GCI of a value near zero
        let c = convert(&study(all(
            row("ca_cfd", 0.3, Some(0.0), true, 0.05, 4e-4, 0.0, 3.0, S3, "L1-L3"),
            row("cna", 0.3, None, true, 0.04, 3.0, 0.0, 3.0, S3, "L1-L3"),
        )))
        .unwrap();
        assert!(c.warnings.len() == 1 && c.warnings[0].contains("near zero"), "{:?}", c.warnings);
        // the normal-force slope is checked too
        let c = convert(&study(all(
            row("ca_cfd", 0.3, Some(0.0), true, 0.04, 0.2, 0.0, 3.0, S3, "L1-L3"),
            row("cna", 0.3, None, true, 1.5, 3.0, 0.0, 3.0, S3, "L1-L3"),
        )))
        .unwrap();
        assert!(c.warnings.len() == 1 && c.warnings[0].contains("cn_rel") && c.warnings[0].contains("from cna"), "{:?}", c.warnings);
        // a resolved family, and a centre of pressure (absolute), give none
        let c = convert(&study(all(
            row("ca_cfd", 0.3, Some(0.0), true, 0.04, 0.2, 0.0, 3.0, S3, "L1-L3"),
            row("cna", 0.3, None, true, 0.04, 3.0, 0.0, 3.0, S3, "L1-L3"),
        )))
        .unwrap();
        assert!(c.warnings.is_empty(), "{:?}", c.warnings);
    }

    #[test]
    fn a_computed_quantity_of_value_zero_has_no_relative_uncertainty_and_says_so() {
        let g = study(vec![
            row("cna", 1.0, None, true, 0.04, 3.0, 0.0, 3.0, S3, "L1-L3"),
            row("ca_cfd", 1.0, Some(0.0), true, 0.04, 0.0, 0.0, 3.0, S3, "L1-L3"),
            row("xcp_alpha0", 1.0, None, true, 0.04, 0.4, 0.0, 3.0, S3, "L1-L3"),
        ]);
        let c = convert(&g).unwrap();
        assert!(c.rows.is_empty());
        assert_eq!(c.missing[0].reasons, vec![("ca_rel".to_string(), "ca_cfd has an uncertainty but no relative one (its value is zero)".to_string())]);
    }

    /// A row where the GCI of the finest triplet is not computed and the least-squares uncertainty is: `preferred_uncertainty` holds it.
    #[allow(clippy::too_many_arguments)]
    fn ls_row(quantity: &str, mach: f64, alpha: Option<f64>, u_abs: f64, f1: f64, iter: f64, fs: f64, poor: Option<f64>) -> Value {
        let mut r = row(quantity, mach, alpha, false, 0.0, f1, iter, 3.0, S3, "L1-L3");
        r["preferred_uncertainty"] = json!({
            "source": "least_squares",
            "percent": 100.0 * u_abs / f1.abs(),
            "abs": u_abs,
            "fs": fs,
            "poor_fit": poor.is_some(),
            "poor_fit_factor": poor,
        });
        r["ls_result"] = json!("computed");
        r
    }

    #[test]
    fn the_standard_deviation_is_half_the_uncertainty_whatever_the_factor_of_safety() {
        assert_eq!(standard_deviation(0.1), 0.05);
        assert_eq!(COVERAGE_FACTOR, 2.0);
        // rows that differ only in the factor of safety (3, 1.25, 2, none) give the same standard deviation
        let sigma = |fs: Option<f64>| {
            let mut ca = row("ca_cfd", 1.0, Some(0.0), true, 0.04, 0.1, 0.0, 3.0, S3, "L1-L3");
            match fs {
                Some(f) => ca["preferred_uncertainty"]["fs"] = json!(f),
                None => {
                    ca["preferred_uncertainty"].as_object_mut().unwrap().remove("fs");
                }
            }
            let g = study(vec![
                row("cna", 1.0, None, true, 0.04, 3.0, 0.0, 3.0, S3, "L1-L3"),
                ca,
                row("xcp_alpha0", 1.0, None, true, 0.04, 0.4, 0.0, 3.0, S3, "L1-L3"),
            ]);
            convert(&g).unwrap().rows[0].ca_rel
        };
        for fs in [Some(3.0), Some(1.25), Some(2.0), None] {
            assert!((sigma(fs) - 0.02).abs() < 1e-15, "{fs:?}: {}", sigma(fs));
        }
    }

    #[test]
    fn a_quantity_that_only_the_least_squares_estimate_covers_gives_a_row() {
        // Mach 2: the GCI of the three finest levels is not computed for cna and ca_cfd (computed = false), the least-squares uncertainty is
        let g = study(vec![
            ls_row("cna", 2.0, None, 0.12, 3.0, 3e-4, 3.0, None),
            ls_row("ca_cfd", 2.0, Some(0.0), 0.005, 0.1, 1e-4, 1.25, None),
            row("xcp_alpha0", 2.0, None, true, 0.02, 0.4, 0.0, 1.25, S3, "L1-L3"),
        ]);
        let c = convert(&g).unwrap();
        assert_eq!((c.rows.len(), c.missing.len(), c.warnings.len()), (1, 0, 0), "{:?} {:?}", c.missing, c.warnings);
        let r = &c.rows[0];
        // cna: U = 0.12 (factor 3), sigma = 0.06 of 3.0 = 0.02, iterative 3e-4 / 3.0 = 1e-4
        assert!((r.cn_rel - (0.02f64).hypot(1e-4)).abs() < 1e-15, "{}", r.cn_rel);
        // ca_cfd: U = 0.005 (factor 1.25), sigma = 0.005 / 2 = 0.0025 of 0.1 = 0.025, iterative 1e-4 / 0.1 = 1e-3
        assert!((r.ca_rel - (0.025f64).hypot(1e-3)).abs() < 1e-15, "{}", r.ca_rel);
        assert!((r.xcp_abs - 0.004).abs() < 1e-15);
        assert_eq!(r.source, "numerical (cfd-gci L1-L3; Fs cn=3 ca=1.25 xcp=1.25; least squares cn ca)");
    }

    #[test]
    fn the_estimate_that_cfd_gci_prefers_is_the_one_used() {
        // the GCI of the triplet is computed, and the least-squares uncertainty is the larger: cfd-gci prefers it
        let mut cna = row("cna", 1.0, None, true, 0.04, 3.0, 0.0, 3.0, S3, "L1-L3");
        cna["preferred_uncertainty"] = json!({ "source": "least_squares", "percent": 8.0, "abs": 0.24, "fs": 3.0, "poor_fit": false, "poor_fit_factor": null });
        let g = study(vec![
            cna,
            row("ca_cfd", 1.0, Some(0.0), true, 0.04, 0.1, 0.0, 3.0, S3, "L1-L3"),
            row("xcp_alpha0", 1.0, None, true, 0.04, 0.4, 0.0, 3.0, S3, "L1-L3"),
        ]);
        let r = convert(&g).unwrap().rows.remove(0);
        assert!((r.cn_rel - 0.04).abs() < 1e-15, "0.24 / 2 / 3.0, not the GCI 0.04 / 2: {}", r.cn_rel);
        assert!((r.ca_rel - 0.02).abs() < 1e-15);
    }

    #[test]
    fn a_poor_fit_still_gives_a_row_and_a_warning() {
        let g = study(vec![
            ls_row("cna", 1.0, None, 0.3, 3.0, 0.0, 3.0, Some(4.2)),
            row("ca_cfd", 1.0, Some(0.0), true, 0.04, 0.1, 0.0, 3.0, S3, "L1-L3"),
            row("xcp_alpha0", 1.0, None, true, 0.04, 0.4, 0.0, 3.0, S3, "L1-L3"),
        ]);
        let c = convert(&g).unwrap();
        assert_eq!(c.rows.len(), 1);
        assert!((c.rows[0].cn_rel - 0.05).abs() < 1e-15, "the value is not changed: {}", c.rows[0].cn_rel);
        assert_eq!(c.warnings.len(), 1, "{:?}", c.warnings);
        let w = &c.warnings[0];
        assert!(w.starts_with("[IY-O563] Mach 1: cn_rel from cna rests on a poor least-squares fit") && w.contains("4.2 times"), "{w}");
        // a good fit does not warn
        let ok = study(vec![
            ls_row("cna", 1.0, None, 0.3, 3.0, 0.0, 3.0, None),
            row("ca_cfd", 1.0, Some(0.0), true, 0.04, 0.1, 0.0, 3.0, S3, "L1-L3"),
            row("xcp_alpha0", 1.0, None, true, 0.04, 0.4, 0.0, 3.0, S3, "L1-L3"),
        ]);
        assert!(convert(&ok).unwrap().warnings.is_empty());
    }

    #[test]
    fn a_least_squares_uncertainty_above_the_value_is_unresolved_like_a_gci() {
        let g = study(vec![
            row("cna", 1.0, None, true, 0.04, 3.0, 0.0, 3.0, S3, "L1-L3"),
            ls_row("ca_cfd", 1.0, Some(0.0), 0.5, 0.1, 0.0, 3.0, None),
            row("xcp_alpha0", 1.0, None, true, 0.04, 0.4, 0.0, 3.0, S3, "L1-L3"),
        ]);
        let c = convert(&g).unwrap();
        assert!((c.rows[0].ca_rel - 2.5).abs() < 1e-15);
        assert!(
            c.warnings.len() == 1
                && c.warnings[0].starts_with("[IY-O562] Mach 1: ca_rel = 2.500 from ca_cfd, its reported uncertainty is 500 % of the value 0.1000"),
            "{:?}",
            c.warnings
        );
    }

    #[test]
    fn where_neither_estimate_is_computed_the_reason_names_both() {
        let mut cna = row("cna", 1.0, None, false, 0.0, 3.0, 0.0, 3.0, S3, "L1-L3");
        cna["ls_result"] = json!("not computed: G4 iterative: iterative error not negligible: the uncertainty of level 2 is 2e-5");
        let g = study(vec![
            cna,
            // three levels: no least-squares result at all
            row("ca_cfd", 1.0, Some(0.0), false, 0.0, 0.1, 0.0, 3.0, S3, "L1-L3"),
            row("xcp_alpha0", 1.0, None, true, 0.04, 0.4, 0.0, 3.0, S3, "L1-L3"),
        ]);
        let c = convert(&g).unwrap();
        assert!(c.rows.is_empty());
        assert_eq!(c.missing[0].reasons[0], ("cn_rel".to_string(), "cna not computed (G4 iterative); least squares not computed (G4 iterative)".to_string()));
        assert_eq!(c.missing[0].reasons[1], ("ca_rel".to_string(), "ca_cfd not computed (G4 iterative)".to_string()));
    }

    #[test]
    fn a_result_without_preferred_uncertainty_is_read_as_its_gci() {
        let mut v = vec![
            row("cna", 1.0, None, true, 0.04, 3.0, 0.0, 3.0, S3, "L1-L3"),
            row("ca_cfd", 1.0, Some(0.0), true, 0.04, 0.1, 0.0, 1.25, S3, "L1-L3"),
            row("xcp_alpha0", 1.0, None, true, 0.04, 0.4, 0.0, 3.0, S3, "L1-L3"),
        ];
        for r in &mut v {
            r.as_object_mut().unwrap().remove("preferred_uncertainty");
        }
        let r = convert(&study(v)).unwrap().rows.remove(0);
        assert!((r.cn_rel - 0.02).abs() < 1e-15 && (r.ca_rel - 0.04 / 2.0).abs() < 1e-15 && (r.xcp_abs - 0.04 * 0.4 / 2.0).abs() < 1e-15, "{r:?}");
        assert!(r.source.contains("Fs cn=3 ca=1.25 xcp=3"), "{}", r.source);
    }

    /// The finest-triplet rows of `cfd-gci --json` on four real cone levels (Euler, M 2.35, written by the command with the
    /// least-squares uncertainty): `cna` and `ca_cfd` fail G4, the centre of pressure fails the asymptotic range of the GCI
    /// (G7) but has a least-squares uncertainty of the factor of safety 1.25.
    const CONE_FOUR_LEVELS: &str = include_str!("../tests/data/cfd_gci_cone_four_levels.json");

    #[test]
    fn real_rows_of_four_levels_give_the_centre_of_pressure_from_the_least_squares_uncertainty() {
        let g: Value = serde_json::from_str(CONE_FOUR_LEVELS).unwrap();
        let c = convert(&g).unwrap();
        // the normal force and the axial force have neither estimate, so there is no row
        assert!(c.rows.is_empty() && c.missing.len() == 1);
        let m = &c.missing[0];
        assert_eq!(m.mach, 2.35);
        assert_eq!(m.reasons.iter().map(|r| r.0.as_str()).collect::<Vec<_>>(), vec!["cn_rel", "ca_rel"]);
        assert!(m.reasons[0].1.starts_with("cna not computed (G4 iterative); least squares not computed (G4 iterative)"), "{:?}", m.reasons);
        assert!(m.reasons[1].1.starts_with("ca_cfd not computed (G4 iterative); least squares not computed (G4 iterative)"), "{:?}", m.reasons);
        // the centre of pressure: the larger least-squares U of the two quantities (xcp_alpha0, 0.0031560 m, factor 1.25), sigma = U / 2
        assert_eq!(m.available.len(), 1);
        let want = (0.0031560022368578976f64 / 2.0).hypot(4.159604797079873e-05);
        assert!((m.available[0].1 - want).abs() < 1e-12, "{} vs {want}", m.available[0].1);
        // with a normal force and an axial force from the least squares as well, the Mach number gets its row
        let mut rows = g["results"].as_array().unwrap().clone();
        rows.retain(|r| !matches!(r["quantity"].as_str(), Some("cna" | "ca_cfd")));
        rows.push(ls_row("cna", 2.35, None, 0.012, 3.0566, 3.4e-4, 1.25, None));
        rows.push(ls_row("ca_cfd", 2.35, Some(0.0), 0.0012, 0.096, 1.3e-5, 3.0, None));
        for r in &mut rows {
            r["size_factors"] = json!([0.453, 0.59, 0.768]);
        }
        let c = convert(&json!({ "results": rows })).unwrap();
        assert_eq!((c.rows.len(), c.missing.len(), c.warnings.len()), (1, 0, 0), "{:?} {:?}", c.missing, c.warnings);
        let r = &c.rows[0];
        assert!((r.xcp_abs - want).abs() < 1e-12);
        assert!((r.cn_rel - (0.012f64 / 2.0 / 3.0566).hypot(3.4e-4 / 3.0566)).abs() < 1e-12, "{}", r.cn_rel);
        assert!((r.ca_rel - (0.0012f64 / 2.0 / 0.096).hypot(1.3e-5 / 0.096)).abs() < 1e-12, "{}", r.ca_rel);
        assert!(r.source.ends_with("; least squares cn ca xcp)") && r.source.contains("Fs cn=1.25 ca=3 xcp=1.25"), "{}", r.source);
    }

    // ----- the study that uses the table ---------------------------------------------------------------------------

    use crate::config::AeroMethod;

    /// examples/sample.toml (Barrowman) as a short Monte Carlo study, output in a private temp directory.
    fn sample_study(tag: &str) -> (Config, TempDir) {
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
        let mut cfg = Config::from_value(toml::from_str(include_str!("../../../examples/sample.toml")).unwrap(), Some(&dir)).unwrap();
        let td = TempDir::new(&format!("cli_unc_{tag}"));
        cfg.output.dir = td.to_path_buf();
        cfg.output.kml = false;
        cfg.recovery.enabled = false;
        cfg.dispersion.mode = sim::DispersionMode::MonteCarlo;
        cfg.dispersion.monte_carlo.samples = 6;
        (cfg, td)
    }

    fn read_json(cfg: &Config, name: &str) -> Value {
        serde_json::from_str(&std::fs::read_to_string(cfg.out_dir().join(name)).unwrap()).unwrap()
    }

    /// The columns of `dispersion_mc.csv`: header and rows.
    fn read_csv(cfg: &Config) -> (Vec<String>, Vec<Vec<String>>) {
        let text = std::fs::read_to_string(cfg.out_dir().join("dispersion_mc.csv")).unwrap();
        let mut lines = text.lines().map(|l| l.split(',').map(str::to_string).collect::<Vec<_>>());
        (lines.next().unwrap(), lines.collect())
    }

    const TABLE: &str = "mach,cn_rel,ca_rel,xcp_abs,source\n0.5,0.05,0.10,0.002,numerical (cfd-gci)\n1.5,0.12,0.18,0.010,numerical+model\n3.0,0.08,0.12,0.004,numerical (cfd-gci)\n";

    fn put_table(cfg: &Config, text: &str) {
        std::fs::create_dir_all(cfg.out_dir()).unwrap();
        std::fs::write(cfg.out_dir().join(FILE_NAME), text).unwrap();
    }

    #[test]
    fn a_table_study_records_its_mode_and_the_table_and_adds_the_draw_columns() {
        let (mut cfg, _td) = sample_study("table");
        cfg.dispersion.monte_carlo.aero_uncertainty = sim::AeroUncertaintyMode::Table;
        put_table(&cfg, TABLE);
        assert_eq!(crate::run_dispersion(&cfg).unwrap(), None);
        let j = read_json(&cfg, "dispersion_summary.json");
        let a = &j["aero_uncertainty"];
        assert_eq!(a["mode"], "table");
        assert_eq!(a["file"].as_str().unwrap(), cfg.out_dir().join(FILE_NAME).display().to_string());
        assert_eq!(a["hash"].as_str().unwrap(), AeroUncertainty::parse(TABLE, "t").unwrap().hash_hex());
        assert_eq!(a["mach_correlation"], 1.0);
        let rows = a["sigma"].as_array().unwrap();
        assert_eq!(rows.len(), 3);
        assert_eq!(
            (rows[1]["mach"].as_f64(), rows[1]["cn_rel"].as_f64(), rows[1]["xcp_abs"].as_f64(), rows[1]["source"].as_str()),
            (Some(1.5), Some(0.12), Some(0.01), Some("numerical+model"))
        );
        // the draws of every sample, after the columns of the scalar study; the scalar draws are not applied
        let (head, data) = read_csv(&cfg);
        let n = head.len();
        assert_eq!(&head[n - 5..], ["stable", "broadside_time", "aero_cn_z", "aero_ca_z", "aero_xcp_z"]);
        assert!(data.iter().all(|r| r.len() == n));
        let col = |name: &str| head.iter().position(|h| h == name).unwrap();
        assert!(data.iter().all(|r| r[col("cn_scale")] == "0" && r[col("ca_scale")] == "0"));
        assert!(data.iter().all(|r| ["aero_cn_z", "aero_ca_z", "aero_xcp_z"].iter().all(|c| r[col(c)].parse::<f64>().is_ok())));
    }

    #[test]
    fn a_scalar_study_records_the_scalars_and_writes_no_new_column() {
        let (cfg, _td) = sample_study("scalar");
        // a table beside the aero table does nothing in the scalar mode
        put_table(&cfg, "this is not a table");
        assert_eq!(crate::run_dispersion(&cfg).unwrap(), None);
        let a = read_json(&cfg, "dispersion_summary.json")["aero_uncertainty"].clone();
        assert_eq!((a["mode"].as_str(), a["cn_scale"].as_f64(), a["ca_scale"].as_f64()), (Some("scalar"), Some(0.10), Some(0.15)));
        assert!(a.get("file").is_none() && a.get("sigma").is_none());
        let (head, _) = read_csv(&cfg);
        assert_eq!(head.last().map(String::as_str), Some("broadside_time"));
        assert!(!head.iter().any(|h| h.starts_with("aero_")));
    }

    #[test]
    fn the_table_is_required_and_read_before_the_aero_table_is_built() {
        let (mut cfg, _td) = sample_study("missing");
        cfg.dispersion.monte_carlo.aero_uncertainty = sim::AeroUncertaintyMode::Table;
        let e = crate::run_dispersion(&cfg).unwrap_err().to_string();
        assert!(e.contains("[IY-O062]") && e.contains(FILE_NAME) && e.contains("cfd-uncertainty"), "{e}");
        assert!(!cfg.out_dir().join("aero_table.csv").exists(), "the aero table was not built for a study that cannot run");
        // an invalid table is reported with the code of its error
        put_table(&cfg, "mach,cn_rel,ca_rel,xcp_abs,source\n1.0,0.1,0.1,0.001,a\n0.5,0.1,0.1,0.001,b\n");
        let e = crate::run_dispersion(&cfg).unwrap_err().to_string();
        assert!(e.contains("[IY-A065]") && e.contains("line 3"), "{e}");
    }

    #[test]
    fn the_table_is_read_from_beside_an_external_table_or_from_the_named_path() {
        let (mut cfg, td) = sample_study("where");
        cfg.dispersion.monte_carlo.aero_uncertainty = sim::AeroUncertaintyMode::Table;
        assert_eq!(path(&cfg), cfg.out_dir().join(FILE_NAME));
        // beside an external table
        cfg.aero.method = AeroMethod::Table;
        cfg.aero.table = Some(td.join("tables").join("t.csv"));
        assert_eq!(path(&cfg), td.join("tables").join(FILE_NAME));
        // the explicit key wins; a relative path is relative to the configuration file
        cfg.dispersion.monte_carlo.aero_uncertainty_file = Some("sigma/mine.csv".into());
        assert_eq!(path(&cfg), cfg.base_dir.join("sigma").join("mine.csv"));
        cfg.dispersion.monte_carlo.aero_uncertainty_file = Some(td.join("abs.csv"));
        assert_eq!(path(&cfg), td.join("abs.csv"));
        // a file that is named is the file that is read
        let (mut cfg, td) = sample_study("named");
        cfg.dispersion.monte_carlo.aero_uncertainty = sim::AeroUncertaintyMode::Table;
        cfg.dispersion.monte_carlo.aero_uncertainty_file = Some(td.join("elsewhere.csv"));
        std::fs::write(td.join("elsewhere.csv"), TABLE).unwrap();
        assert_eq!(crate::run_dispersion(&cfg).unwrap(), None);
        let j = read_json(&cfg, "dispersion_summary.json");
        assert_eq!(j["aero_uncertainty"]["file"].as_str().unwrap(), td.join("elsewhere.csv").display().to_string());
    }

    #[test]
    fn an_adopted_aero_table_brings_its_uncertainty_table_with_it() {
        let (mut cfg, td) = sample_study("adopt");
        cfg.dispersion.monte_carlo.aero_uncertainty = sim::AeroUncertaintyMode::Table;
        // an output directory with a table and its uncertainty table ...
        cfg.output.dir = td.join("src");
        crate::prepare(&cfg).unwrap();
        put_table(&cfg, TABLE);
        // ... used by a study with an output directory of its own
        cfg.output.dir = td.join("dst");
        cfg.aero_table_source = Some(td.join("src"));
        assert!(!cfg.out_dir().join(FILE_NAME).exists());
        assert_eq!(crate::run_dispersion(&cfg).unwrap(), None);
        assert_eq!(std::fs::read_to_string(cfg.out_dir().join(FILE_NAME)).unwrap(), TABLE, "the file was copied with the table");
        let j = read_json(&cfg, "dispersion_summary.json");
        assert_eq!(j["aero_uncertainty"]["file"].as_str().unwrap(), cfg.out_dir().join(FILE_NAME).display().to_string());
        // without the file beside the adopted table the study stops with the code, after the table is in place
        let (mut cfg, td) = sample_study("adopt_missing");
        cfg.dispersion.monte_carlo.aero_uncertainty = sim::AeroUncertaintyMode::Table;
        cfg.output.dir = td.join("src");
        crate::prepare(&cfg).unwrap();
        cfg.output.dir = td.join("dst");
        cfg.aero_table_source = Some(td.join("src"));
        let e = crate::run_dispersion(&cfg).unwrap_err().to_string();
        assert!(e.contains("[IY-O062]"), "{e}");
    }

    #[test]
    fn the_run_hash_follows_the_table_of_a_table_study_only() {
        let (mut cfg, _td) = sample_study("hash");
        let scalar = crate::run_hash(&cfg, crate::RunKind::MonteCarlo);
        put_table(&cfg, TABLE);
        assert_eq!(crate::run_hash(&cfg, crate::RunKind::MonteCarlo), scalar, "a scalar study does not read the file");
        cfg.dispersion.monte_carlo.aero_uncertainty = sim::AeroUncertaintyMode::Table;
        let a = crate::run_hash(&cfg, crate::RunKind::MonteCarlo);
        assert_ne!(a, scalar, "the mode is part of the configuration");
        put_table(&cfg, &TABLE.replace("0.12", "0.13"));
        let b = crate::run_hash(&cfg, crate::RunKind::MonteCarlo);
        assert_ne!(a, b, "a changed table is a different study");
        put_table(&cfg, TABLE);
        assert_eq!(crate::run_hash(&cfg, crate::RunKind::MonteCarlo), a);
        // the flight and the wind grid do not depend on it
        for kind in [crate::RunKind::Flight, crate::RunKind::WindGrid] {
            let h = crate::run_hash(&cfg, kind);
            put_table(&cfg, &TABLE.replace("0.12", "0.14"));
            assert_eq!(crate::run_hash(&cfg, kind), h);
            put_table(&cfg, TABLE);
        }
    }

    #[test]
    fn the_scalar_mode_leaves_the_configuration_as_it_was_written_for_the_hash() {
        let (mut cfg, _td) = sample_study("serde");
        let v = serde_json::to_value(&cfg.dispersion.monte_carlo).unwrap();
        assert!(v.get("aero_uncertainty").is_none() && v.get("aero_uncertainty_file").is_none(), "{v}");
        cfg.dispersion.monte_carlo.aero_uncertainty = sim::AeroUncertaintyMode::Table;
        cfg.dispersion.monte_carlo.aero_uncertainty_file = Some("a.csv".into());
        let v = serde_json::to_value(&cfg.dispersion.monte_carlo).unwrap();
        assert_eq!((v["aero_uncertainty"].as_str(), v["aero_uncertainty_file"].as_str()), (Some("table"), Some("a.csv")));
        // read from the configuration file
        let t = r#"[dispersion.monte_carlo]
aero_uncertainty = "table"
aero_uncertainty_file = "u.csv"
"#;
        let m: sim::MonteCarloConfig = toml::from_str::<toml::Value>(t).unwrap()["dispersion"]["monte_carlo"].clone().try_into().unwrap();
        assert_eq!(m.aero_uncertainty, sim::AeroUncertaintyMode::Table);
        assert!(toml::from_str::<toml::Value>("[dispersion.monte_carlo]\naero_uncertainty = \"cfd\"\n").unwrap()["dispersion"]["monte_carlo"]
            .clone()
            .try_into::<sim::MonteCarloConfig>()
            .is_err());
    }

    #[test]
    fn a_wind_grid_study_does_not_read_the_table() {
        let (mut cfg, _td) = sample_study("grid");
        cfg.dispersion.mode = sim::DispersionMode::WindGrid;
        cfg.dispersion.wind_speeds = vec![3.0];
        cfg.dispersion.directions = 2;
        cfg.dispersion.monte_carlo.aero_uncertainty = sim::AeroUncertaintyMode::Table;
        assert_eq!(crate::run_dispersion(&cfg).unwrap(), None, "no table is needed");
        let a = read_json(&cfg, "dispersion_meta.json")["aero_uncertainty"].clone();
        assert_eq!(a["mode"], "none");
        assert!(a["note"].as_str().unwrap().contains("nominal aerodynamics") && a.get("sigma").is_none() && a.get("file").is_none());
    }

    #[test]
    fn a_table_of_zero_sigmas_gives_the_samples_of_zero_scalar_scales() {
        let landings = |cfg: &Config| {
            let (head, data) = read_csv(cfg);
            let cols: Vec<usize> =
                ["landing_east", "landing_north", "apogee", "min_stability_cal"].iter().map(|c| head.iter().position(|h| h == c).unwrap()).collect();
            data.iter().map(|r| cols.iter().map(|&c| r[c].clone()).collect::<Vec<_>>()).collect::<Vec<_>>()
        };
        let (mut zero, _td) = sample_study("zero_scalar");
        zero.dispersion.monte_carlo.cn_scale = 0.0;
        zero.dispersion.monte_carlo.ca_scale = 0.0;
        assert_eq!(crate::run_dispersion(&zero).unwrap(), None);
        let (mut table, _td2) = sample_study("zero_table");
        table.dispersion.monte_carlo.aero_uncertainty = sim::AeroUncertaintyMode::Table;
        put_table(&table, "mach,cn_rel,ca_rel,xcp_abs,source\n0.0,0,0,0,zero\n5.0,0,0,0,zero\n");
        assert_eq!(crate::run_dispersion(&table).unwrap(), None);
        let (a, b) = (landings(&zero), landings(&table));
        assert_eq!(a.len(), 6);
        assert_eq!(a, b);
        // and a table with sigmas moves them
        let (mut wide, _td3) = sample_study("wide_table");
        wide.dispersion.monte_carlo.aero_uncertainty = sim::AeroUncertaintyMode::Table;
        put_table(&wide, "mach,cn_rel,ca_rel,xcp_abs,source\n0.0,0.3,0.3,0.02,wide\n5.0,0.3,0.3,0.02,wide\n");
        crate::run_dispersion(&wide).unwrap();
        assert_ne!(a, landings(&wide));
    }

    #[test]
    fn scalars_that_the_table_mode_does_not_use_warn_only_when_they_differ_from_their_defaults() {
        let (mut cfg, _td) = sample_study("unused_scalars");
        cfg.dispersion.monte_carlo.aero_uncertainty = sim::AeroUncertaintyMode::Table;
        put_table(&cfg, TABLE);
        let loaded = load(&cfg).unwrap().unwrap();
        assert!(warnings(&cfg, &loaded, 1.5).is_empty(), "the defaults always exist");
        cfg.dispersion.monte_carlo.cn_scale = 0.2;
        let w = warnings(&cfg, &loaded, 1.5);
        assert_eq!(w.len(), 1);
        assert!(
            w[0].starts_with("[IY-O560] dispersion.monte_carlo.cn_scale = 0.2 is not used with aero_uncertainty = \"table\"") && !w[0].contains("ca_scale"),
            "{}",
            w[0]
        );
        cfg.dispersion.monte_carlo.ca_scale = 0.0;
        let w = warnings(&cfg, &loaded, 1.5);
        assert!(w.len() == 1 && w[0].contains("cn_scale = 0.2 and dispersion.monte_carlo.ca_scale = 0 are not used"), "{w:?}");
        // the whole study: in the warnings of the summary, the exit status is unchanged
        assert_eq!(crate::run_dispersion(&cfg).unwrap(), None);
        let j = read_json(&cfg, "dispersion_summary.json");
        assert!(j["warnings"].as_array().unwrap().iter().any(|w| w.as_str().unwrap().starts_with("[IY-O560]")), "{}", j["warnings"]);
        // and none with the defaults
        let (mut cfg, _td) = sample_study("unused_scalars_defaults");
        cfg.dispersion.monte_carlo.aero_uncertainty = sim::AeroUncertaintyMode::Table;
        put_table(&cfg, TABLE);
        assert_eq!(crate::run_dispersion(&cfg).unwrap(), None);
        let j = read_json(&cfg, "dispersion_summary.json");
        assert!(!j["warnings"].as_array().unwrap().iter().any(|w| w.as_str().unwrap().contains("IY-O56")), "{}", j["warnings"]);
        let record = read_json(&cfg, "dispersion_summary.json")["aero_uncertainty"].clone();
        assert_eq!(record["aero_table_source_hash"], read_json(&cfg, "aero_table.json")["source_hash"]);
    }

    #[test]
    fn a_centre_of_pressure_sigma_that_is_large_against_the_body_warns() {
        let (mut cfg, _td) = sample_study("xcp_plausible");
        cfg.dispersion.monte_carlo.aero_uncertainty = sim::AeroUncertaintyMode::Table;
        // 0.01 m of a 1.5 m body: fine; 0.4 m (a centimetre value written as metres) and exactly the limit: the limit does not warn
        put_table(&cfg, TABLE);
        let loaded = load(&cfg).unwrap().unwrap();
        assert!(warnings(&cfg, &loaded, 1.5).is_empty());
        put_table(&cfg, "mach,cn_rel,ca_rel,xcp_abs,source\n1.0,0.1,0.1,0.15,limit\n");
        assert!(warnings(&cfg, &load(&cfg).unwrap().unwrap(), 1.5).is_empty());
        put_table(&cfg, "mach,cn_rel,ca_rel,xcp_abs,source\n1.0,0.1,0.1,0.4,slip\n");
        let w = warnings(&cfg, &load(&cfg).unwrap().unwrap(), 1.5);
        assert!(w.len() == 1 && w[0].starts_with("[IY-O561]") && w[0].contains("0.4 m") && w[0].contains("10 % of the body length 1.5 m"), "{w:?}");
        // the study runs and carries the warning; the sigma is not clamped
        assert_eq!(crate::run_dispersion(&cfg).unwrap(), None);
        let j = read_json(&cfg, "dispersion_summary.json");
        assert!(j["warnings"].as_array().unwrap().iter().any(|w| w.as_str().unwrap().starts_with("[IY-O561]")));
    }

    #[test]
    fn the_uncertainty_table_travels_with_an_adopted_aero_table() {
        assert!(crate::AERO_SIDE_FILES.contains(&FILE_NAME));
    }
}
