// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! The Mach-dependent uncertainty of an aerodynamic table: the file `aero_uncertainty.csv`.
//!
//! One row per Mach number, in increasing order:
//!
//! ```text
//! mach,cn_rel,ca_rel,xcp_abs,source
//! 0.8,0.06,0.10,0.004,numerical (cfd-gci)
//! 1.2,0.12,0.14,0.009,numerical+model
//! ```
//!
//! * `cn_rel`: relative 1-sigma of the normal-force family (the coefficients `dispersion.monte_carlo.cn_scale` scales);
//! * `ca_rel`: relative 1-sigma of the axial family (the coefficients `ca_scale` scales);
//! * `xcp_abs`: 1-sigma of the centre-of-pressure position \[m\];
//! * `source`: free text of the row (where the value comes from).
//!
//! The columns are found by name, in any order; further columns are ignored. Blank lines and lines that start with `#` are
//! skipped. A field with a comma is written in double quotes (a quote inside is doubled). Between two rows the three
//! sigmas are interpolated linearly in Mach; below the first and above the last row the edge value holds.

use anyhow::{bail, Context, Result};
use serde::Serialize;
use std::path::Path;

/// File name of the uncertainty beside a table.
pub const FILE_NAME: &str = "aero_uncertainty.csv";

/// The columns of the file, in the order they are written.
pub const COLUMNS: [&str; 5] = ["mach", "cn_rel", "ca_rel", "xcp_abs", "source"];

/// One row of the file.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Row {
    pub mach: f64,
    /// Relative 1-sigma of the normal-force family.
    pub cn_rel: f64,
    /// Relative 1-sigma of the axial family.
    pub ca_rel: f64,
    /// 1-sigma of the centre-of-pressure position \[m\].
    pub xcp_abs: f64,
    pub source: String,
}

/// The three sigmas at one Mach number.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Sigma {
    pub cn_rel: f64,
    pub ca_rel: f64,
    pub xcp_abs: f64,
}

/// A validated uncertainty table: at least one row, Mach strictly increasing and not negative, every value finite and every
/// sigma not negative.
#[derive(Debug, Clone, PartialEq)]
pub struct AeroUncertainty {
    rows: Vec<Row>,
    hash: u64,
}

fn fnv1a(text: &str) -> u64 {
    text.bytes().fold(0xcbf2_9ce4_8422_2325u64, |h, b| (h ^ b as u64).wrapping_mul(0x100_0000_01b3))
}

/// Splits one CSV line into fields; a field in double quotes may hold commas and doubled quotes.
fn split_fields(line: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut quoted = false;
    let mut chars = line.chars().peekable();
    while let Some(c) = chars.next() {
        match (c, quoted) {
            ('"', true) if chars.peek() == Some(&'"') => {
                cur.push('"');
                chars.next();
            }
            ('"', true) => quoted = false,
            ('"', false) if cur.trim().is_empty() => {
                cur.clear();
                quoted = true;
            }
            (',', false) => out.push(std::mem::take(&mut cur)),
            _ => cur.push(c),
        }
    }
    out.push(cur);
    out.into_iter().map(|f| f.trim().to_string()).collect()
}

impl AeroUncertainty {
    /// Validates rows built in memory (the converter's); the errors are those of a file.
    pub fn new(rows: Vec<Row>) -> Result<Self> {
        let hash = fnv1a(&render(&rows));
        Self::checked(rows, hash, "the uncertainty table", &[])
    }

    fn checked(rows: Vec<Row>, hash: u64, origin: &str, lines: &[usize]) -> Result<Self> {
        let at = |i: usize| match lines.get(i) {
            Some(l) => format!("{origin} line {l}"),
            None => format!("{origin} row {}", i + 1),
        };
        if rows.is_empty() {
            bail!("[IY-A066] {origin} has no rows: it needs at least one Mach number");
        }
        for (i, r) in rows.iter().enumerate() {
            for (name, v) in [("mach", r.mach), ("cn_rel", r.cn_rel), ("ca_rel", r.ca_rel), ("xcp_abs", r.xcp_abs)] {
                if !v.is_finite() {
                    bail!("[IY-A063] {}: {name} is not a finite number ({v})", at(i));
                }
            }
            for (name, v) in [("cn_rel", r.cn_rel), ("ca_rel", r.ca_rel), ("xcp_abs", r.xcp_abs)] {
                if v < 0.0 {
                    bail!("[IY-A064] {}: {name} = {v} is negative; a standard deviation cannot be", at(i));
                }
            }
            if r.mach < 0.0 {
                bail!("[IY-A065] {}: mach = {} is negative", at(i), r.mach);
            }
            if i > 0 && r.mach <= rows[i - 1].mach {
                bail!(
                    "[IY-A065] {}: mach = {} does not exceed the Mach number {} of the row before it; the rows must be sorted by Mach, each Mach number once",
                    at(i),
                    r.mach,
                    rows[i - 1].mach
                );
            }
        }
        Ok(Self { rows, hash })
    }

    /// Parses the text of a file; `origin` names it in the errors.
    pub fn parse(text: &str, origin: &str) -> Result<Self> {
        let text = text.strip_prefix('\u{feff}').unwrap_or(text);
        let mut lines = text.lines().enumerate().map(|(i, l)| (i + 1, l.trim())).filter(|(_, l)| !l.is_empty() && !l.starts_with('#'));
        let Some((_, head)) = lines.next() else { bail!("[IY-A066] {origin} has no rows: it needs a header line and at least one Mach number") };
        let head = split_fields(head);
        let mut col = [0usize; 5];
        let mut missing = Vec::new();
        for (k, name) in COLUMNS.iter().enumerate() {
            match head.iter().position(|h| h == name) {
                Some(p) => col[k] = p,
                None => missing.push(*name),
            }
        }
        if !missing.is_empty() {
            bail!("[IY-A061] {origin}: the header `{}` lacks the column(s) {}; the columns are {}", head.join(","), missing.join(", "), COLUMNS.join(","));
        }
        let mut rows = Vec::new();
        let mut numbers = Vec::new();
        for (ln, line) in lines {
            let f = split_fields(line);
            if f.len() != head.len() {
                bail!("[IY-A062] {origin} line {ln}: {} fields, the header has {}: {line}", f.len(), head.len());
            }
            let mut v = [0.0f64; 4];
            for ((x, name), &c) in v.iter_mut().zip(COLUMNS).zip(&col) {
                *x = f[c].parse::<f64>().with_context(|| format!("[IY-A062] {origin} line {ln}: {name} is not a number: `{}`", f[c]))?;
            }
            rows.push(Row { mach: v[0], cn_rel: v[1], ca_rel: v[2], xcp_abs: v[3], source: f[col[4]].clone() });
            numbers.push(ln);
        }
        Self::checked(rows, fnv1a(text), origin, &numbers)
    }

    /// Reads and validates a file.
    pub fn load(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path).with_context(|| format!("[IY-A060] cannot read the aero uncertainty file {}", path.display()))?;
        Self::parse(&text, &path.display().to_string())
    }

    pub fn rows(&self) -> &[Row] {
        &self.rows
    }

    /// FNV-1a of the file text (of the written form for a table made in memory) as 16 hex digits.
    pub fn hash_hex(&self) -> String {
        format!("{:016x}", self.hash)
    }

    /// The sigmas at `mach`: linear between the two rows around it, the edge row below the first and above the last.
    pub fn at(&self, mach: f64) -> Sigma {
        let sigma = |r: &Row| Sigma { cn_rel: r.cn_rel, ca_rel: r.ca_rel, xcp_abs: r.xcp_abs };
        let (first, last) = (&self.rows[0], &self.rows[self.rows.len() - 1]);
        if mach.is_nan() || mach <= first.mach {
            return sigma(first);
        }
        if mach >= last.mach {
            return sigma(last);
        }
        let i = self.rows.partition_point(|r| r.mach <= mach);
        let (a, b) = (&self.rows[i - 1], &self.rows[i]);
        let t = (mach - a.mach) / (b.mach - a.mach);
        let lerp = |x: f64, y: f64| x + (y - x) * t;
        Sigma { cn_rel: lerp(a.cn_rel, b.cn_rel), ca_rel: lerp(a.ca_rel, b.ca_rel), xcp_abs: lerp(a.xcp_abs, b.xcp_abs) }
    }

    /// The file text: the header and one line per row.
    pub fn to_csv(&self) -> String {
        render(&self.rows)
    }
}

/// A free-text field on one line, in double quotes when it holds a comma or a quote.
fn text_field(s: &str) -> String {
    let s = s.replace(['\n', '\r'], " ");
    if s.contains([',', '"']) {
        format!("\"{}\"", s.replace('"', "\"\""))
    } else {
        s
    }
}

fn render(rows: &[Row]) -> String {
    let mut out = COLUMNS.join(",");
    out.push('\n');
    for r in rows {
        out.push_str(&format!("{},{},{},{},{}\n", r.mach, r.cn_rel, r.ca_rel, r.xcp_abs, text_field(&r.source)));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    const GOOD: &str = "mach,cn_rel,ca_rel,xcp_abs,source\n0.5,0.05,0.10,0.002,numerical\n1.5,0.15,0.20,0.010,\"numerical, model\"\n";

    fn code(text: &str) -> String {
        AeroUncertainty::parse(text, "u.csv").unwrap_err().to_string()
    }

    #[test]
    fn a_file_is_read_by_column_name_and_interpolated_linearly_in_mach() {
        let u = AeroUncertainty::parse(GOOD, "u.csv").unwrap();
        assert_eq!(u.rows().len(), 2);
        assert_eq!(u.rows()[1].source, "numerical, model");
        let s = u.at(1.0);
        assert!((s.cn_rel - 0.10).abs() < 1e-15 && (s.ca_rel - 0.15).abs() < 1e-15 && (s.xcp_abs - 0.006).abs() < 1e-15, "{s:?}");
        // the rows themselves, and the edge value outside the range
        assert_eq!(u.at(0.5), Sigma { cn_rel: 0.05, ca_rel: 0.10, xcp_abs: 0.002 });
        assert_eq!(u.at(1.5), Sigma { cn_rel: 0.15, ca_rel: 0.20, xcp_abs: 0.010 });
        assert_eq!(u.at(0.0), u.at(0.5));
        assert_eq!(u.at(9.0), u.at(1.5));
        assert_eq!(u.at(f64::NAN), u.at(0.5));
    }

    #[test]
    fn a_single_row_holds_everywhere() {
        let u = AeroUncertainty::parse("mach,cn_rel,ca_rel,xcp_abs,source\n1,0.1,0.2,0.003,x\n", "u.csv").unwrap();
        assert_eq!(u.at(0.2), u.at(3.0));
        assert_eq!(u.at(0.2).ca_rel, 0.2);
    }

    #[test]
    fn columns_in_any_order_extra_columns_comments_and_blank_lines() {
        let text = "\u{feff}# written by hand\n\nsource,xcp_abs,note,ca_rel,cn_rel,mach\nA,0.002,n1,0.10,0.05,0.5\n# between\nB,0.010,n2,0.20,0.15,1.5\n";
        let u = AeroUncertainty::parse(text, "u.csv").unwrap();
        assert_eq!(u.rows()[0], Row { mach: 0.5, cn_rel: 0.05, ca_rel: 0.10, xcp_abs: 0.002, source: "A".into() });
        assert_eq!(u.rows()[1].source, "B");
    }

    #[test]
    fn a_missing_column_is_iy_a061() {
        let e = code("mach,cn_rel,xcp_abs,source\n0.5,0.05,0.002,x\n");
        assert!(e.contains("[IY-A061]") && e.contains("ca_rel"), "{e}");
        let e = code("mach,cn_rel,ca_rel,xcp_abs\n0.5,0.05,0.1,0.002\n");
        assert!(e.contains("[IY-A061]") && e.contains("source"), "{e}");
    }

    #[test]
    fn a_malformed_row_is_iy_a062() {
        let e = code("mach,cn_rel,ca_rel,xcp_abs,source\n0.5,0.05,0.1,0.002\n");
        assert!(e.contains("[IY-A062]") && e.contains("line 2"), "{e}");
        let e = code("mach,cn_rel,ca_rel,xcp_abs,source\n0.5,abc,0.1,0.002,x\n");
        assert!(e.contains("[IY-A062]") && e.contains("cn_rel is not a number"), "{e}");
    }

    #[test]
    fn nan_and_infinity_are_iy_a063() {
        for bad in ["NaN", "nan", "inf", "-inf"] {
            for (k, name) in COLUMNS[..4].iter().enumerate() {
                let mut v = ["0.5", "0.05", "0.1", "0.002"];
                v[k] = bad;
                let e = code(&format!("mach,cn_rel,ca_rel,xcp_abs,source\n{},{},{},{},x\n", v[0], v[1], v[2], v[3]));
                assert!(e.contains("[IY-A063]") && e.contains(name), "{bad} in {name}: {e}");
            }
        }
    }

    #[test]
    fn a_negative_sigma_is_iy_a064() {
        for (k, col) in ["cn_rel", "ca_rel", "xcp_abs"].iter().enumerate() {
            let mut v = ["0.05", "0.1", "0.002"];
            v[k] = "-0.001";
            let e = code(&format!("mach,cn_rel,ca_rel,xcp_abs,source\n0.5,{},{},{},x\n", v[0], v[1], v[2]));
            assert!(e.contains("[IY-A064]") && e.contains(col), "{e}");
        }
    }

    #[test]
    fn mach_must_increase_strictly_and_not_be_negative_iy_a065() {
        let row = |m: &str| format!("{m},0.1,0.1,0.001,x\n");
        let head = "mach,cn_rel,ca_rel,xcp_abs,source\n";
        for order in [["1.0", "0.5"], ["1.0", "1.0"]] {
            let e = code(&format!("{head}{}{}", row(order[0]), row(order[1])));
            assert!(e.contains("[IY-A065]") && e.contains("line 3"), "{e}");
        }
        let e = code(&format!("{head}{}", row("-0.1")));
        assert!(e.contains("[IY-A065]"), "{e}");
    }

    #[test]
    fn an_empty_file_is_iy_a066() {
        for text in ["", "# nothing\n\n", "mach,cn_rel,ca_rel,xcp_abs,source\n"] {
            assert!(code(text).contains("[IY-A066]"), "{text:?}");
        }
    }

    #[test]
    fn a_table_made_in_memory_is_validated_like_a_file_and_round_trips() {
        let u = AeroUncertainty::parse(GOOD, "u.csv").unwrap();
        let again = AeroUncertainty::parse(&u.to_csv(), "u.csv").unwrap();
        assert_eq!(u.rows(), again.rows());
        assert_eq!(AeroUncertainty::new(u.rows().to_vec()).unwrap().rows(), u.rows());
        let mut bad = u.rows().to_vec();
        bad[1].mach = 0.1;
        assert!(AeroUncertainty::new(bad).unwrap_err().to_string().contains("[IY-A065]"));
        assert!(AeroUncertainty::new(Vec::new()).unwrap_err().to_string().contains("[IY-A066]"));
    }

    #[test]
    fn the_hash_follows_the_text() {
        let a = AeroUncertainty::parse(GOOD, "u.csv").unwrap();
        let b = AeroUncertainty::parse(&GOOD.replace("0.05", "0.06"), "u.csv").unwrap();
        assert_eq!(a.hash_hex().len(), 16);
        assert_ne!(a.hash_hex(), b.hash_hex());
        assert_eq!(a.hash_hex(), AeroUncertainty::parse(GOOD, "other.csv").unwrap().hash_hex());
    }

    #[test]
    fn a_missing_file_is_iy_a060() {
        let e = AeroUncertainty::load(Path::new("/nonexistent/aero_uncertainty.csv")).unwrap_err().to_string();
        assert!(e.contains("[IY-A060]"), "{e}");
    }
}
