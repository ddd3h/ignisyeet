// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Reference fitting. Residuals are prediction minus reference; xcp is always internal SI.
use aero::{
    calibration::{Calibration, Row},
    AeroTable,
};
use anyhow::{bail, Context, Result};
use serde::Serialize;
use std::path::PathBuf;

#[derive(clap::Args)]
pub struct Args {
    pub reference: PathBuf,
    /// Configuration and conditions for which the fit is valid.
    #[arg(long)]
    pub scope: String,
    #[arg(long)]
    pub out: PathBuf,
    /// Also write the JSON summary to FILE.
    #[arg(long)]
    pub json: Option<PathBuf>,
    #[arg(long)]
    pub table: Option<PathBuf>,
    #[arg(long, default_value = "auto")]
    pub model: String,
    #[arg(long, default_value_t = 0)]
    pub min_points: usize,
    /// Write leave-one-Mach-out residual RMS, not a statistical standard deviation.
    /// Using it as a 1-sigma width in dispersion is a user modelling choice.
    #[arg(long)]
    pub uncertainty: bool,
    /// Reference diameter in metres, for references without a table.
    #[arg(long)]
    pub diameter: Option<f64>,
    /// Body length in metres, for references without a table.
    #[arg(long)]
    pub length: Option<f64>,
}

#[derive(Clone, Debug)]
struct Reference {
    mach: f64,
    quantity: String,
    value: f64,
    raw: f64,
    sigma: Option<f64>,
    used: bool,
    ref_point: f64,
}

// Same single-record CSV grammar as the overlay, including quoted provenance.
fn fields(line: &str) -> Result<Vec<String>> {
    let mut result = Vec::new();
    let mut field = String::new();
    let mut quoted = false;
    let mut closed = false;
    let mut chars = line.chars().peekable();
    while let Some(c) = chars.next() {
        match c {
            '"' if quoted && chars.peek() == Some(&'"') => {
                field.push('"');
                chars.next();
            }
            '"' if quoted => {
                quoted = false;
                closed = true;
            }
            '"' if field.is_empty() && !closed => quoted = true,
            ',' if !quoted => {
                result.push(std::mem::take(&mut field));
                closed = false;
            }
            _ if !quoted && (closed || c == '"') => bail!("invalid quote"),
            _ => field.push(c),
        }
    }
    if quoted {
        bail!("unclosed quote");
    }
    result.push(field);
    Ok(result)
}

fn parse(text: &str, table: Option<&AeroTable>, diameter: Option<f64>) -> Result<Vec<Reference>> {
    let mut lines = text.trim_start_matches('\u{feff}').lines().filter(|l| !l.trim().is_empty() && !l.trim_start().starts_with('#'));
    let head = fields(lines.next().context("missing header")?)?;
    for name in ["mach", "quantity", "value"] {
        if !head.iter().any(|h| h == name) {
            bail!("missing column {name}");
        }
    }
    let mut rows = Vec::new();
    for (i, line) in lines.enumerate() {
        let f = fields(line).with_context(|| format!("row {}", i + 1))?;
        if f.len() != head.len() {
            bail!("row {}: field count differs from header", i + 1);
        }
        let get = |name: &str| head.iter().position(|h| h == name).map_or("", |j| f[j].trim());
        let number = |name: &str| -> Result<Option<f64>> {
            if get(name).is_empty() {
                return Ok(None);
            }
            let v: f64 = get(name).parse().with_context(|| format!("row {}: invalid {name}", i + 1))?;
            if !v.is_finite() {
                bail!("row {}: non-finite {name}", i + 1);
            }
            Ok(Some(v))
        };
        let mach = number("mach")?.context("missing mach")?;
        if mach < 0.0 {
            bail!("negative Mach");
        }
        let quantity = get("quantity");
        if !["cna", "ca0", "xcp", "cma"].contains(&quantity) {
            bail!("[IY-O064] row {}: unknown quantity {quantity}", i + 1);
        }
        let unit = get("unit");
        if !(unit.is_empty() || quantity == "xcp" && ["m", "cal"].contains(&unit) || ["cna", "cma"].contains(&quantity) && unit == "1/rad") {
            bail!("[IY-O064] row {}: unknown unit {unit}", i + 1);
        }
        let scale = if unit == "cal" { diameter.context("[IY-O065] calibre units require --diameter or --table")? } else { 1.0 };
        let value = number("value")?.context("missing value")? * scale;
        if quantity != "xcp" && value == 0.0 {
            bail!("zero reference cannot define relative error");
        }
        let ref_point = number("ref_point_cal")?.unwrap_or(0.0);
        let raw = if let Some(v) = number("model")? {
            v * scale
        } else {
            let t = table.context("[IY-O066] row without model needs --table")?;
            if mach < t.meta.machs[0] || mach > *t.meta.machs.last().unwrap() {
                bail!("[IY-O067] row {}: Mach {mach} outside table", i + 1);
            }
            let alpha = number("alpha_eff_deg")?.unwrap_or(0.0).to_radians();
            if alpha.abs() > t.meta.alphas_deg.last().copied().unwrap_or(0.0).to_radians() {
                bail!("angle outside table");
            }
            let c = t.probe(mach, alpha);
            let cna = if alpha == 0.0 { c.cna } else { c.cn / alpha };
            match quantity {
                "cna" => cna,
                "xcp" => c.xcp,
                "ca0" => t.probe(mach, 0.0).ca_off,
                _ => -cna * (c.xcp / t.meta.ref_diameter - ref_point),
            }
        };
        if ["cna", "ca0"].contains(&quantity) && raw == 0.0 {
            bail!("zero model cannot define factor");
        }
        let sigma = number("sigma_rel")?.map(|s| if quantity == "xcp" { s * scale } else { s });
        if sigma.is_some_and(|s| s <= 0.0) {
            bail!("sigma_rel must be positive");
        }
        let used = match get("use") {
            "" | "1" => true,
            "0" => false,
            _ => bail!("use must be 0 or 1"),
        };
        rows.push(Reference { mach, quantity: quantity.to_owned(), value, raw, sigma, used, ref_point });
    }
    if rows.is_empty() {
        bail!("no reference rows");
    }
    Ok(rows)
}

#[derive(Clone, Debug)]
struct Curve {
    model: String,
    points: Vec<(f64, f64)>,
    intercept: f64,
    slope: f64,
    origin: f64,
}
impl Curve {
    fn at(&self, m: f64) -> f64 {
        if self.model != "pointwise" {
            return self.intercept + self.slope * (m - self.origin);
        }
        let i = self.points.partition_point(|p| p.0 < m);
        if i == 0 {
            return self.points[0].1;
        }
        if i == self.points.len() {
            return self.points[i - 1].1;
        }
        let (a, b) = (self.points[i - 1], self.points[i]);
        a.1 + (b.1 - a.1) * (m - a.0) / (b.0 - a.0)
    }
}
fn target(r: &Reference) -> f64 {
    if r.quantity == "xcp" {
        r.value - r.raw
    } else {
        r.value / r.raw
    }
}
fn predict(r: &Reference, correction: f64) -> f64 {
    if r.quantity == "xcp" {
        r.raw + correction
    } else {
        r.raw * correction
    }
}
fn error(r: &Reference, prediction: f64) -> f64 {
    (prediction - r.value) / if r.quantity == "xcp" { 1.0 } else { r.value.abs() }
}
fn rms(v: &[f64]) -> f64 {
    (v.iter().map(|x| x * x).sum::<f64>() / v.len() as f64).sqrt()
}
fn mean(v: &[f64]) -> f64 {
    v.iter().sum::<f64>() / v.len() as f64
}
fn finite(values: impl IntoIterator<Item = f64>) -> Result<()> {
    if values.into_iter().any(|v| !v.is_finite()) {
        bail!("[IY-O068] non-finite calibration weight or fit result; check measurement values and sigma_rel");
    }
    Ok(())
}
fn solve(rows: &[&Reference], model: &str, weighted: bool) -> Result<Curve> {
    let weights: Vec<f64> = rows
        .iter()
        .map(|r| {
            if weighted {
                let sigma = r.sigma.unwrap() * if r.quantity == "xcp" { 1.0 } else { target(r).abs() };
                1.0 / sigma.powi(2)
            } else {
                1.0
            }
        })
        .collect();
    finite(weights.iter().copied())?;
    if weights.iter().any(|&w| w <= 0.0) {
        bail!("[IY-O068] calibration weight must be positive; check sigma_rel and reference/model ratios");
    }
    finite(rows.iter().map(|r| target(r)))?;
    let total = weights.iter().sum::<f64>();
    finite([total])?;
    let mx = rows.iter().zip(&weights).map(|(r, w)| r.mach * w).sum::<f64>() / total;
    let my = rows.iter().zip(&weights).map(|(r, w)| target(r) * w).sum::<f64>() / total;
    let mut slope = 0.0;
    if model == "linear" {
        let xx = rows.iter().zip(&weights).map(|(r, w)| w * (r.mach - mx).powi(2)).sum::<f64>();
        finite([xx])?;
        if xx <= 0.0 {
            bail!("[IY-O068] linear model requires distinct Mach numbers");
        }
        slope = rows.iter().zip(&weights).map(|(r, w)| w * (r.mach - mx) * (target(r) - my)).sum::<f64>() / xx;
    }
    let mut points: Vec<(f64, f64)> = Vec::new();
    for r in rows {
        if points.last().is_none_or(|p| p.0 != r.mach) {
            let group: Vec<_> = rows.iter().zip(&weights).filter(|(a, _)| a.mach == r.mach).collect();
            points.push((r.mach, group.iter().map(|(a, w)| target(a) * *w).sum::<f64>() / group.iter().map(|(_, w)| **w).sum::<f64>()));
        }
    }
    finite([mx, my, slope])?;
    finite(points.iter().map(|p| p.1))?;
    Ok(Curve { model: model.into(), points, intercept: my, slope, origin: mx })
}

#[derive(Serialize)]
struct Family {
    quantity: String,
    model: String,
    n: usize,
    distinct_machs: usize,
    mach_min: Option<f64>,
    mach_max: Option<f64>,
    error_unit: String,
    raw_rms: Option<f64>,
    raw_mean: Option<f64>,
    in_sample_rms: Option<f64>,
    loo_rms: Option<f64>,
    loo_max: Option<f64>,
    mean_correction: Option<f64>,
    standard_error: Option<f64>,
    need: String,
    warnings: Vec<String>,
    #[serde(skip)]
    curve: Option<Curve>,
    #[serde(skip)]
    loo: Vec<(f64, Curve)>,
}
fn fit(rows: &[Reference], q: &str, requested: &str, min: usize) -> Result<Family> {
    let mut r: Vec<_> = rows.iter().filter(|r| r.quantity == q && r.used).collect();
    r.sort_by(|a, b| a.mach.total_cmp(&b.mach));
    let mut machs: Vec<_> = r.iter().map(|r| r.mach).collect();
    machs.dedup();
    let mut f = Family {
        quantity: q.into(),
        model: "not calibrated".into(),
        n: r.len(),
        distinct_machs: machs.len(),
        mach_min: machs.first().copied(),
        mach_max: machs.last().copied(),
        error_unit: if q == "xcp" { "m" } else { "relative" }.into(),
        raw_rms: None,
        raw_mean: None,
        in_sample_rms: None,
        loo_rms: None,
        loo_max: None,
        mean_correction: None,
        standard_error: None,
        need: "not_significant".into(),
        warnings: Vec::new(),
        curve: None,
        loo: Vec::new(),
    };
    if r.is_empty() {
        return Ok(f);
    }
    let weighted = r.iter().all(|r| r.sigma.is_some());
    let candidates = if requested == "auto" { vec!["constant", "linear"] } else { vec![requested] };
    let mut best = f64::INFINITY;
    for model in candidates {
        let required = match model {
            "constant" => 3,
            "linear" => 4,
            "pointwise" => 2,
            _ => bail!("[IY-O068] unknown model {model}"),
        }
        .max(min);
        if machs.len() < required {
            continue;
        }
        let curve = solve(&r, model, weighted)?;
        let mut loo = Vec::new();
        let mut errors = Vec::new();
        for &m in &machs {
            let train: Vec<_> = r.iter().copied().filter(|r| r.mach != m).collect();
            let c = solve(&train, model, weighted)?;
            errors.extend(r.iter().filter(|r| r.mach == m).map(|r| error(r, predict(r, c.at(m)))));
            loo.push((m, c));
        }
        let score = rms(&errors);
        finite(errors.iter().copied().chain([score]))?;
        if score < best - 1e-12 {
            best = score;
            f.model = model.into();
            f.curve = Some(curve);
            f.loo = loo;
            f.loo_rms = Some(score);
            f.loo_max = Some(errors.iter().map(|x| x.abs()).fold(0.0, f64::max));
        }
    }
    let raw: Vec<_> = r.iter().map(|r| error(r, r.raw)).collect();
    f.raw_rms = Some(rms(&raw));
    f.raw_mean = Some(mean(&raw));
    if let Some(c) = &f.curve {
        let inside: Vec<_> = r.iter().map(|r| error(r, predict(r, c.at(r.mach)))).collect();
        f.in_sample_rms = Some(rms(&inside));
        let corrections: Vec<_> = r.iter().map(|r| target(r) - if q == "xcp" { 0.0 } else { 1.0 }).collect();
        let avg = mean(&corrections);
        let se = (corrections.iter().map(|x| (x - avg).powi(2)).sum::<f64>() / ((r.len() - 1) * r.len()) as f64).sqrt();
        f.mean_correction = Some(avg);
        f.standard_error = Some(se);
        f.need = if avg.abs() <= se + 1e-14 {
            "not_significant"
        } else if avg.abs() > 2.0 * se && best < rms(&raw) {
            "needed"
        } else {
            "marginal"
        }
        .into();
        if requested == "pointwise" || best > 0.7 * rms(&raw) {
            f.warnings.push(format!("[IY-O566] {q}: over-fit risk"));
        }
    } else {
        f.warnings.push(format!("[IY-O567] {q}: too few distinct used Machs for {requested} (n={})", machs.len()));
    }
    if machs.len() < 5 {
        f.warnings.push(format!("[IY-O568] {q}: fewer than 5 distinct used Machs"));
    }
    finite([f.raw_rms, f.raw_mean, f.in_sample_rms, f.loo_rms, f.loo_max, f.mean_correction, f.standard_error].into_iter().flatten())?;
    Ok(f)
}
fn correction(f: &Family, mach: f64) -> f64 {
    f.curve.as_ref().map_or(if f.quantity == "xcp" { 0.0 } else { 1.0 }, |c| c.at(mach.clamp(f.mach_min.unwrap(), f.mach_max.unwrap())))
}

pub fn run(args: Args) -> Result<()> {
    if args.scope.trim().is_empty() {
        bail!("[IY-O069] scope must describe the configuration");
    }
    if !["auto", "constant", "linear", "pointwise"].contains(&args.model.as_str()) {
        bail!("[IY-O068] unknown model {}", args.model);
    }
    let table = args.table.as_deref().map(AeroTable::load).transpose()?;
    let diameter = table.as_ref().map(|t| t.meta.ref_diameter).or(args.diameter);
    let length = table.as_ref().map(|t| t.meta.length).or(args.length);
    for v in [diameter, length].into_iter().flatten() {
        if !v.is_finite() || v <= 0.0 {
            bail!("[IY-O065] dimensions must be finite and positive");
        }
    }
    let text = std::fs::read_to_string(&args.reference).with_context(|| format!("[IY-O063] cannot read {}", args.reference.display()))?;
    let mut rows = parse(&text, table.as_ref(), diameter).context("[IY-O063] malformed calibration reference")?;
    rows.sort_by(|a, b| a.mach.total_cmp(&b.mach));
    if rows.iter().any(|r| r.quantity == "xcp" || r.quantity == "cma") && diameter.is_none() {
        bail!("[IY-O065] xcp reports and Cma require --diameter or --table");
    }
    if rows.iter().any(|r| r.quantity == "xcp" && r.used) && length.is_none() {
        bail!("[IY-O065] xcp fitting requires --length or --table");
    }
    let families: Vec<_> = ["cna", "ca0", "xcp"].iter().map(|q| fit(&rows, q, &args.model, args.min_points)).collect::<Result<_>>()?;
    let mut machs: Vec<_> = rows.iter().filter(|r| r.used && r.quantity != "cma").map(|r| r.mach).collect();
    machs.sort_by(f64::total_cmp);
    machs.dedup();
    if machs.is_empty() {
        bail!("[IY-O068] no used fitting rows");
    }
    let lower = families.iter().filter(|f| f.curve.is_some()).filter_map(|f| f.mach_min).fold(f64::NEG_INFINITY, f64::max);
    let upper = families.iter().filter(|f| f.curve.is_some()).filter_map(|f| f.mach_max).fold(f64::INFINITY, f64::min);
    let dropped_machs: Vec<_> = machs.iter().copied().filter(|m| *m < lower || *m > upper).collect();
    machs.retain(|m| *m >= lower && *m <= upper);
    if machs.len() < 2 {
        bail!("[IY-O068] intersection of calibrated family Mach ranges has fewer than 2 Mach points");
    }
    let range_report =
        families.iter().map(|f| format!("# {}: fitted Mach range {:?} to {:?}; {}\n", f.quantity, f.mach_min, f.mach_max, f.model)).collect::<String>();
    let range_report = format!("{range_report}# Mach values dropped from overlay: {dropped_machs:?}\n");
    const RESIDUAL_NOTE: &str = "Leave-one-Mach-out residual RMS is a residual scale, not a statistical standard deviation. Using these values as 1-sigma widths in dispersion is a modelling choice of the user.";
    let filename = args.reference.file_name().unwrap().to_string_lossy();
    let source =
        families.iter().map(|f| format!("{}: {}, n={}, loo_rms={:.9}", f.quantity, f.model, f.n, f.loo_rms.unwrap_or(0.0))).collect::<Vec<_>>().join("; ");
    let overlay = Calibration::new_with_scope(
        machs
            .iter()
            .map(|&mach| Row {
                mach,
                cn_factor: correction(&families[0], mach),
                ca_factor: correction(&families[1], mach),
                xcp_shift: correction(&families[2], mach),
                source: format!("calibrate: {source}; {filename}"),
            })
            .collect(),
        args.scope.clone(),
    )?;
    if let Some(l) = length {
        overlay.validate_length(l)?;
    }
    let mut report = format!("{range_report}# {RESIDUAL_NOTE}\n");
    report.push_str(
        "mach,quantity,reference,model_raw,correction,calibrated_model,in_sample_error,loo_error,in_sample_error_cal,loo_error_cal,used,prediction_only\n",
    );
    let mut cma = Vec::new();
    for r in &rows {
        if r.quantity == "cma" {
            let find = |q: &str| rows.iter().find(|a| a.mach == r.mach && a.quantity == q);
            let (cn, xcp) = match (find("cna"), find("xcp")) {
                (Some(c), Some(x)) => (c.raw, x.raw),
                _ => {
                    let t = table.as_ref().context("[IY-O068] Cma check requires cna and xcp rows at the same Mach or --table")?;
                    let c = t.probe(r.mach, 0.0);
                    (c.cna, c.xcp)
                }
            };
            let d = diameter.unwrap();
            let raw = -cn * (xcp / d - r.ref_point);
            let calibrated = -cn * correction(&families[0], r.mach) * ((xcp + correction(&families[2], r.mach)) / d - r.ref_point);
            cma.push(serde_json::json!({"mach":r.mach,"reference":r.value,"model_raw":r.raw,"raw_implied":raw,"calibrated_implied":calibrated,"raw_error_pct":error(r,raw)*100.0,"calibrated_error_pct":error(r,calibrated)*100.0,"report_only":true}));
            report.push_str(&format!(
                "{:.9},cma,{:.9},{:.9},,{:.9},{:.9},,,,{},{}\n",
                r.mach,
                r.value,
                r.raw,
                calibrated,
                error(r, calibrated) * 100.0,
                u8::from(r.used),
                u8::from(!r.used)
            ));
            continue;
        }
        let f = families.iter().find(|f| f.quantity == r.quantity).unwrap();
        let corr = correction(f, r.mach);
        let calibrated = predict(r, corr);
        let scale = if r.quantity == "xcp" { 1.0 } else { 100.0 };
        let inside = error(r, calibrated);
        let loo = if r.used { f.loo.iter().find(|(m, _)| *m == r.mach).map(|(_, c)| error(r, predict(r, c.at(r.mach)))) } else { None };
        let fmt = |v: Option<f64>| v.map_or(String::new(), |x| format!("{x:.9}"));
        report.push_str(&format!(
            "{:.9},{},{:.9},{:.9},{:.9},{:.9},{:.9},{},{},{},{},{}\n",
            r.mach,
            r.quantity,
            r.value,
            r.raw,
            corr,
            calibrated,
            inside * scale,
            fmt(loo.map(|v| v * scale)),
            fmt((r.quantity == "xcp").then(|| inside / diameter.unwrap())),
            fmt(loo.filter(|_| r.quantity == "xcp").map(|v| v / diameter.unwrap())),
            u8::from(r.used),
            u8::from(!r.used)
        ));
    }
    let warnings: Vec<_> = families.iter().flat_map(|f| f.warnings.iter().cloned()).collect();
    let json = serde_json::json!({"scope":args.scope,"reference":filename,"diameter_m":diameter,"length_m":length,"families":families,"overlay_machs":machs,"dropped_machs":dropped_machs,"uncertainty_statement":RESIDUAL_NOTE,"cma_check":cma,"warnings":warnings,"statement":"Fitted to the reference, not a validation. Leave-one-Mach-out is not an independent test."});
    let uncertainty = if args.uncertainty {
        if families.iter().any(|f| f.loo_rms.is_none()) {
            bail!("[IY-O068] --uncertainty requires LOO estimates for all three families");
        }
        Some(
            aero::uncertainty::AeroUncertainty::new(
                machs
                    .iter()
                    .map(|&mach| aero::uncertainty::Row {
                        mach,
                        cn_rel: families[0].loo_rms.unwrap(),
                        ca_rel: families[1].loo_rms.unwrap(),
                        xcp_abs: families[2].loo_rms.unwrap(),
                        source: format!("calibration leave-one-out ({filename})"),
                    })
                    .collect(),
            )?
            .to_csv(),
        )
    } else {
        None
    };
    std::fs::create_dir_all(&args.out)?;
    if let Some(path) = &args.json {
        crate::outfile::write(path, format!("{}\n", serde_json::to_string_pretty(&json)?))?;
    }
    for (name, text) in [
        ("aero_calibration.csv", overlay.to_csv_string()),
        ("aero_calibration_report.csv", report),
        ("aero_calibration.json", format!("{}\n", serde_json::to_string_pretty(&json)?)),
    ] {
        crate::outfile::write(&args.out.join(name), text)?;
    }
    if let Some(text) = uncertainty {
        crate::outfile::write(&args.out.join("aero_uncertainty.csv"), format!("# {RESIDUAL_NOTE}\n{text}"))?;
    }
    let display = |value: Option<f64>| value.map_or_else(|| "not calibrated".to_owned(), |v| format!("{v:.6}"));
    for f in &families {
        println!(
            "{}: {} n={} raw={}, in-sample={}, LOO={} [{}], {}",
            f.quantity,
            f.model,
            f.n,
            display(f.raw_rms),
            display(f.in_sample_rms),
            display(f.loo_rms),
            f.error_unit,
            f.need
        );
    }
    print!("{range_report}");
    if args.uncertainty {
        println!("{RESIDUAL_NOTE}");
    }
    super::print_warnings(&warnings);
    println!("Fitted to the reference, not a validation. Leave-one-Mach-out is not an independent test.");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    fn planted(n: usize, slope: f64) -> Vec<Reference> {
        (0..n)
            .map(|i| Reference {
                mach: i as f64,
                quantity: "cna".into(),
                value: 10.0 * (1.1 + slope * i as f64),
                raw: 10.0,
                sigma: None,
                used: true,
                ref_point: 0.0,
            })
            .collect()
    }
    #[test]
    fn constant_linear_and_auto_recover_planted_factors() {
        for (slope, model) in [(0.0, "constant"), (0.03, "linear")] {
            let f = fit(&planted(6, slope), "cna", "auto", 0).unwrap();
            assert_eq!(f.model, model);
            assert!(f.loo_rms.unwrap() < 1e-14);
            assert!((correction(&f, 2.5) - (1.1 + 2.5 * slope)).abs() < 1e-14);
            assert_eq!(f.need, "needed");
        }
    }
    #[test]
    fn four_point_loo_matches_hand_mean() {
        let mut rows = planted(4, 0.0);
        for (r, y) in rows.iter_mut().zip([1.0, 1.1, 1.2, 1.3]) {
            r.value = y * 10.0;
        }
        let f = fit(&rows, "cna", "constant", 0).unwrap();
        for ((m, c), expected) in f.loo.iter().zip([1.2, 3.5 / 3.0, 3.4 / 3.0, 1.1]) {
            assert!((c.at(*m) - expected).abs() < 1e-14);
        }
    }
    #[test]
    fn weighted_fit_and_missing_sigma_fallback() {
        let mut rows = planted(3, 0.0);
        rows[2].value = 20.0;
        for r in &mut rows {
            r.sigma = Some(1.0);
        }
        rows[2].sigma = Some(10.0);
        let f = fit(&rows, "cna", "constant", 0).unwrap();
        assert!((correction(&f, 1.0) - (2.0 / 1.1 + 2.0 / 400.0) / (2.0 / 1.21 + 1.0 / 400.0)).abs() < 1e-14);
        rows[0].sigma = None;
        assert!((correction(&fit(&rows, "cna", "constant", 0).unwrap(), 1.0) - 1.4).abs() < 1e-14);
    }
    #[test]
    fn relative_ratio_weights_recover_planted_constant() {
        let mut rows = planted(3, 0.0);
        for (r, ratio) in rows.iter_mut().zip([1.0, 2.0, 4.0]) {
            r.value = r.raw * ratio;
            r.sigma = Some(0.1);
        }
        let fitted = fit(&rows, "cna", "constant", 0).unwrap();
        // Inverse ratio variances give (1 + 1/2 + 1/4)/(1 + 1/4 + 1/16).
        assert!((correction(&fitted, 1.0) - 4.0 / 3.0).abs() < 1e-14);
        assert!((correction(&fitted, 1.0) - 7.0 / 3.0).abs() > 0.9);
        for r in &mut rows {
            r.quantity = "xcp".into();
            r.value = r.raw + r.value / r.raw;
        }
        let fitted = fit(&rows, "xcp", "constant", 0).unwrap();
        assert!((correction(&fitted, 1.0) - 7.0 / 3.0).abs() < 1e-14);
    }
    #[test]
    fn minimums_and_duplicate_mach_holdout() {
        assert!(fit(&planted(2, 0.0), "cna", "constant", 0).unwrap().curve.is_none());
        assert!(fit(&planted(3, 0.0), "cna", "linear", 0).unwrap().curve.is_none());
        assert!(fit(&planted(4, 0.0), "cna", "constant", 5).unwrap().curve.is_none());
        let mut rows = planted(4, 0.0);
        rows.push(rows[0].clone());
        let f = fit(&rows, "cna", "constant", 0).unwrap();
        assert_eq!(f.loo.len(), 4);
        assert_eq!(f.n, 5);
        assert!(f.loo.iter().all(|(_, c)| c.points.len() == 3));
    }
    #[test]
    fn excluded_row_predicted_and_pointwise_risk() {
        let mut rows = planted(4, 0.0);
        rows[3].value = 50.0;
        rows[3].used = false;
        let f = fit(&rows, "cna", "constant", 0).unwrap();
        assert_eq!(f.n, 3);
        assert!((predict(&rows[3], correction(&f, 3.0)) - 11.0).abs() < 1e-14);
        let f = fit(&rows, "cna", "pointwise", 0).unwrap();
        assert!(f.warnings.iter().any(|w| w.contains("over-fit")));
    }
    #[test]
    fn unit_conversion_and_reference_rejections() {
        let a = parse("mach,quantity,value,model,unit,sigma_rel\n1,xcp,5,4,cal,0.1", None, Some(0.03)).unwrap();
        let b = parse("mach,quantity,value,model,unit,sigma_rel\n1,xcp,0.15,0.12,m,0.003", None, Some(0.03)).unwrap();
        assert_eq!(a[0].value, b[0].value);
        assert_eq!(a[0].raw, b[0].raw);
        assert_eq!(a[0].sigma, b[0].sigma);
        for row in ["-1,cna,1,1", "1,unknown,1,1", "1,cna,NaN,1", "1,cna,1,", "1,cna,1,0"] {
            assert!(parse(&format!("mach,quantity,value,model\n{row}"), None, None).is_err());
        }
    }
    #[test]
    fn table_secant_raw_axial_and_outside_range() {
        let table = AeroTable::from_fn(
            aero::table::TableMeta { ref_area: 0.01, ref_diameter: 0.1, length: 1.0, machs: vec![0.0, 2.0], alphas_deg: vec![0.0, 10.0], ..Default::default() },
            |_, alpha| aero::AeroCoeffs { cna: 10.0, cn: 12.0 * alpha.to_radians(), ca_off: 0.4 + alpha, xcp: 0.5, ..Default::default() },
        );
        let rows = parse("# comment\nextra,quantity,mach,value,alpha_eff_deg\nx,cna,1,12,10\nx,ca0,1,0.4,10", Some(&table), Some(0.1)).unwrap();
        assert!((rows[0].raw - 12.0).abs() < 1e-12);
        assert_eq!(rows[1].raw, 0.4);
        let error = parse("mach,quantity,value\n3,cna,12", Some(&table), Some(0.1)).unwrap_err();
        assert!(error.to_string().contains("IY-O067"));
    }

    #[test]
    fn need_unity_and_marginal() {
        let mut rows = planted(4, 0.0);
        for r in &mut rows {
            r.value = 10.0;
        }
        assert_eq!(fit(&rows, "cna", "constant", 0).unwrap().need, "not_significant");
        for (r, y) in rows.iter_mut().zip([0.9, 1.0, 1.1, 1.2]) {
            r.value = y * 10.0;
        }
        assert_eq!(fit(&rows, "cna", "constant", 0).unwrap().need, "not_significant");
        for r in &mut rows {
            r.value += 0.3;
        }
        assert_eq!(fit(&rows, "cna", "constant", 0).unwrap().need, "marginal");
    }
    #[test]
    fn deterministic_outputs_and_overlay_round_trip() {
        let dir = crate::test_tmp::TempDir::new("calibrate_output");
        let reference = dir.join("reference.csv");
        let mut text = "mach,quantity,value,model,use\n".to_string();
        for i in (0..5).rev() {
            for (q, v, raw) in [("cna", 11.0, 10.0), ("ca0", 0.33, 0.3), ("xcp", 0.51, 0.5), ("cma", -56.1, -50.0)] {
                text.push_str(&format!("{i},{q},{v},{raw},1\n"));
            }
        }
        text.push_str("6,cna,99,10,0\n");
        std::fs::write(&reference, text).unwrap();
        let args = || Args {
            reference: reference.clone(),
            scope: "test rocket".into(),
            out: dir.join("out"),
            json: None,
            table: None,
            model: "auto".into(),
            min_points: 0,
            uncertainty: true,
            diameter: Some(0.1),
            length: Some(1.0),
        };
        run(args()).unwrap();
        let names = ["aero_calibration.csv", "aero_calibration.json", "aero_calibration_report.csv", "aero_uncertainty.csv"];
        let before: Vec<_> = names.iter().map(|n| std::fs::read(dir.join("out").join(n)).unwrap()).collect();
        run(args()).unwrap();
        for (n, b) in names.iter().zip(before) {
            assert_eq!(b, std::fs::read(dir.join("out").join(n)).unwrap());
        }
        let c = Calibration::load(&dir.join("out/aero_calibration.csv")).unwrap();
        assert!((c.factors_at(2.0).cn - 1.1).abs() < 1e-14);
        let json: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(dir.join("out/aero_calibration.json")).unwrap()).unwrap();
        assert!((json["cma_check"][0]["calibrated_implied"].as_f64().unwrap() + 56.1).abs() < 1e-12);
        let report = std::fs::read_to_string(dir.join("out/aero_calibration_report.csv")).unwrap();
        assert!(report.lines().filter(|line| !line.starts_with('#')).nth(1).unwrap().starts_with("0.000000000,"));
        assert!(report.contains("residual scale, not a statistical standard deviation"));
        let uncertainty = std::fs::read_to_string(dir.join("out/aero_uncertainty.csv")).unwrap();
        assert!(uncertainty.starts_with("# Leave-one-Mach-out residual RMS"));
        assert!(uncertainty.contains("modelling choice of the user"));
        assert!(report.lines().last().unwrap().ends_with(",0,1"));
        assert!(report.lines().filter(|line| line.contains(",cma,")).all(|line| line.ends_with(",1,0")));
        aero::uncertainty::AeroUncertainty::load(&dir.join("out/aero_uncertainty.csv")).unwrap();
    }
}
