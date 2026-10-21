// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Opt-in Mach-dependent corrections fitted to a user reference, not validation.

use anyhow::{bail, Context, Result};
use serde::Serialize;
use std::path::Path;

/// File name of the calibration beside a table.
pub const FILE_NAME: &str = "aero_calibration.csv";

/// The columns of the file, in the order they are written.
pub const COLUMNS: [&str; 5] = ["mach", "cn_factor", "ca_factor", "xcp_shift", "source"];

/// One row of the file.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Row {
    pub mach: f64,
    /// Multiplier of the normal-force family.
    pub cn_factor: f64,
    /// Multiplier of the axial family.
    pub ca_factor: f64,
    /// Shift of the centre-of-pressure position \[m\].
    pub xcp_shift: f64,
    pub source: String,
}

/// The three corrections at one Mach number.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Factors {
    pub cn: f64,
    pub ca: f64,
    pub xcp: f64,
}

/// A validated, opt-in correction fitted to a reference.
#[derive(Debug, Clone, PartialEq)]
pub struct Calibration {
    rows: Vec<Row>,
    hash: u64,
    scope: String,
}

fn fnv1a(text: &str) -> u64 {
    text.bytes().fold(0xcbf2_9ce4_8422_2325u64, |h, b| (h ^ b as u64).wrapping_mul(0x100_0000_01b3))
}

/// Splits one CSV line into fields; a field in double quotes may hold commas and doubled quotes.
fn split_fields(line: &str) -> Result<Vec<String>> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let (mut quoted, mut closed) = (false, false);
    let mut chars = line.chars().peekable();
    while let Some(c) = chars.next() {
        match (c, quoted) {
            ('"', true) if chars.peek() == Some(&'"') => {
                cur.push('"');
                chars.next();
            }
            ('"', true) => {
                quoted = false;
                closed = true;
            }
            ('"', false) if cur.trim().is_empty() && !closed => {
                cur.clear();
                quoted = true;
            }
            (',', false) => {
                out.push(std::mem::take(&mut cur).trim().to_string());
                closed = false;
            }
            (_, false) if closed && c.is_whitespace() => {}
            ('"', false) => bail!("unexpected quote"),
            (_, false) if closed => bail!("text after closing quote"),
            _ => cur.push(c),
        }
    }
    if quoted {
        bail!("unclosed quote");
    }
    out.push(cur.trim().to_string());
    Ok(out)
}

impl Calibration {
    /// Validates rows built in memory (the converter's); the errors are those of a file.
    pub fn new(rows: Vec<Row>) -> Result<Self> {
        Self::new_with_scope(rows, String::new())
    }

    pub fn new_with_scope(mut rows: Vec<Row>, scope: String) -> Result<Self> {
        for r in &mut rows {
            r.source = r.source.replace(['\n', '\r'], " ").trim().to_string();
        }
        let mut c = Self::checked(rows, scope.replace(['\n', '\r'], " ").trim().to_string(), "the calibration table", &[])?;
        c.hash = fnv1a(&c.to_csv_string());
        Ok(c)
    }

    fn checked(rows: Vec<Row>, scope: String, origin: &str, lines: &[usize]) -> Result<Self> {
        let at = |i: usize| match lines.get(i) {
            Some(l) => format!("{origin} line {l}"),
            None => format!("{origin} row {}", i + 1),
        };
        if rows.is_empty() {
            bail!("[IY-A073] {origin} has no rows: it needs at least one Mach number");
        }
        for (i, r) in rows.iter().enumerate() {
            for (name, v) in [("mach", r.mach), ("cn_factor", r.cn_factor), ("ca_factor", r.ca_factor), ("xcp_shift", r.xcp_shift)] {
                if !v.is_finite() {
                    bail!("[IY-A070] {}: {name} is not a finite number ({v})", at(i));
                }
            }
            for (name, v, lo, hi) in [("cn_factor", r.cn_factor, 0.5, 2.0), ("ca_factor", r.ca_factor, 0.5, 3.0)] {
                if !(lo..=hi).contains(&v) {
                    bail!("[IY-A071] {}: {name} = {v} must be in {lo}..={hi}", at(i));
                }
            }
            if r.mach < 0.0 {
                bail!("[IY-A072] {}: mach = {} is negative", at(i), r.mach);
            }
            if i > 0 && r.mach <= rows[i - 1].mach {
                bail!(
                    "[IY-A072] {}: mach = {} does not exceed the Mach number {} of the row before it; the rows must be sorted by Mach, each Mach number once",
                    at(i),
                    r.mach,
                    rows[i - 1].mach
                );
            }
        }
        Ok(Self { rows, hash: 0, scope })
    }

    /// Parses the text of a file; `origin` names it in the errors.
    pub fn parse(text: &str, origin: &str) -> Result<Self> {
        let text = text.strip_prefix('\u{feff}').unwrap_or(text);
        let mut lines = text.lines().enumerate().map(|(i, l)| (i + 1, l.trim())).filter(|(_, l)| !l.is_empty() && !l.starts_with('#'));
        let Some((head_ln, head)) = lines.next() else { bail!("[IY-A073] {origin} has no rows: it needs a header line and at least one Mach number") };
        let head = split_fields(head).with_context(|| format!("[IY-A069] {origin} line {head_ln}: malformed CSV header"))?;
        let mut col = [0usize; 5];
        let mut missing = Vec::new();
        for (k, name) in COLUMNS.iter().enumerate() {
            match head.iter().position(|h| h == name) {
                Some(p) => col[k] = p,
                None => missing.push(*name),
            }
        }
        if !missing.is_empty() {
            bail!("[IY-A068] {origin}: the header `{}` lacks the column(s) {}; the columns are {}", head.join(","), missing.join(", "), COLUMNS.join(","));
        }
        let mut rows = Vec::new();
        let mut numbers = Vec::new();
        for (ln, line) in lines {
            let f = split_fields(line).with_context(|| format!("[IY-A069] {origin} line {ln}: malformed CSV row"))?;
            if f.len() != head.len() {
                bail!("[IY-A069] {origin} line {ln}: {} fields, the header has {}: {line}", f.len(), head.len());
            }
            let mut v = [0.0f64; 4];
            for ((x, name), &c) in v.iter_mut().zip(COLUMNS).zip(&col) {
                *x = f[c].parse::<f64>().with_context(|| format!("[IY-A069] {origin} line {ln}: {name} is not a number: `{}`", f[c]))?;
            }
            rows.push(Row { mach: v[0], cn_factor: v[1], ca_factor: v[2], xcp_shift: v[3], source: f[col[4]].clone() });
            numbers.push(ln);
        }
        let scope = text.lines().filter_map(|l| l.trim().strip_prefix("# scope:")).map(str::trim).collect::<Vec<_>>().join("; ");
        let mut c = Self::checked(rows, scope, origin, &numbers)?;
        c.hash = fnv1a(&c.to_csv_string());
        Ok(c)
    }

    /// Reads and validates a file.
    pub fn load(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path).with_context(|| format!("[IY-A067] cannot read the aero calibration file {}", path.display()))?;
        Self::parse(&text, &path.display().to_string())
    }

    pub fn rows(&self) -> &[Row] {
        &self.rows
    }

    /// FNV-1a of the canonical parsed content, including scope, as 16 hex digits.
    pub fn hash_hex(&self) -> String {
        format!("{:016x}", self.hash)
    }

    /// The factors at `mach`: linear between the two rows around it, the edge row below the first and above the last.
    pub fn factors_at(&self, mach: f64) -> Factors {
        let factors = |r: &Row| Factors { cn: r.cn_factor, ca: r.ca_factor, xcp: r.xcp_shift };
        let (first, last) = (&self.rows[0], &self.rows[self.rows.len() - 1]);
        if mach.is_nan() || mach <= first.mach {
            return factors(first);
        }
        if mach >= last.mach {
            return factors(last);
        }
        let i = self.rows.partition_point(|r| r.mach <= mach);
        let (a, b) = (&self.rows[i - 1], &self.rows[i]);
        let t = (mach - a.mach) / (b.mach - a.mach);
        let lerp = |x: f64, y: f64| x + (y - x) * t;
        Factors { cn: lerp(a.cn_factor, b.cn_factor), ca: lerp(a.ca_factor, b.ca_factor), xcp: lerp(a.xcp_shift, b.xcp_shift) }
    }

    /// The file text: the header and one line per row.
    pub fn to_csv_string(&self) -> String {
        format!("# scope: {}\n{}", self.scope, render(&self.rows))
    }

    pub fn save(&self, path: &Path) -> Result<()> {
        std::fs::write(path, self.to_csv_string()).with_context(|| format!("[IY-A067] cannot write calibration file {}", path.display()))
    }

    pub fn scope(&self) -> &str {
        &self.scope
    }
    pub fn hash(&self) -> u64 {
        self.hash
    }
    pub fn mach_range(&self) -> (f64, f64) {
        (self.rows[0].mach, self.rows[self.rows.len() - 1].mach)
    }

    /// Check the dimensional shift against the table's body length.
    pub fn validate_length(&self, length: f64) -> Result<()> {
        for (i, r) in self.rows.iter().enumerate() {
            if r.xcp_shift != 0.0 && (!length.is_finite() || length <= 0.0 || r.xcp_shift.abs() >= 0.1 * length) {
                bail!("[IY-A074] calibration row {}: |xcp_shift| = {} must be less than 0.1 * body length ({length} m)", i + 1, r.xcp_shift.abs());
            }
        }
        Ok(())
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
        out.push_str(&format!("{},{},{},{},{}\n", r.mach, r.cn_factor, r.ca_factor, r.xcp_shift, text_field(&r.source)));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    const GOOD: &str = "# scope: own reference\nmach,cn_factor,ca_factor,xcp_shift,source\n0.5,1,1,0,A\n1.5,2,3,0.01,\"B, C\"\n";
    #[test]
    fn interpolation_edges_and_canonical_round_trip() {
        let c = Calibration::parse(GOOD, "c.csv").unwrap();
        assert_eq!(c.factors_at(1.0), Factors { cn: 1.5, ca: 2.0, xcp: 0.005 });
        assert_eq!(c.factors_at(0.0), c.factors_at(0.5));
        assert_eq!(c.factors_at(3.0), c.factors_at(1.5));
        assert_eq!(c.hash(), Calibration::parse(&c.to_csv_string(), "other").unwrap().hash());
        assert_eq!(c.scope(), "own reference");
        assert_eq!(c.mach_range(), (0.5, 1.5));
        let dir = crate::test_tmp::TempDir::new("calibration_round_trip");
        let path = dir.join(FILE_NAME);
        c.save(&path).unwrap();
        assert_eq!(Calibration::load(&path).unwrap(), c);
        assert_ne!(c.hash(), Calibration::parse(&GOOD.replace("own reference", "other"), "c").unwrap().hash());
    }
    #[test]
    fn column_order_comments_and_extra_fields() {
        let c = Calibration::parse("# comment\nsource,ca_factor,xcp_shift,mach,extra,cn_factor\nA,1,0,0,n,1\n", "c").unwrap();
        assert_eq!(c.factors_at(1.0), Factors { cn: 1.0, ca: 1.0, xcp: 0.0 });
    }
    #[test]
    fn rejects_invalid_rows_and_names_the_rule() {
        for (text, code) in [
            ("", "A073"),
            ("mach,source\n0,x", "A068"),
            (&GOOD.replace("0.5,1,1,0,A", "0.5,1,1,0"), "A069"),
            (&GOOD.replace("0.5,1", "abc,1"), "A069"),
            (&GOOD.replace("0.5,1,1,0,A", "0.5,1,1,0,\"A"), "A069"),
            (&GOOD.replace("0.5,1", "-1,1"), "A072"),
            (&GOOD.replace("1.5,2", "0.5,2"), "A072"),
            (&GOOD.replace("1.5,2", "0.1,2"), "A072"),
            (&GOOD.replace("0.5,1,1", "0.5,0,1"), "A071"),
            (&GOOD.replace("0.5,1,1", "0.5,1,3.1"), "A071"),
        ] {
            assert!(Calibration::parse(text, "c").unwrap_err().to_string().contains(code));
        }
        for bad in ["NaN", "inf", "-inf"] {
            for col in 0..4 {
                let mut row = ["0", "1", "1", "0"];
                row[col] = bad;
                let text = format!("{}\n{},x", COLUMNS.join(","), row.join(","));
                assert!(Calibration::parse(&text, "c").unwrap_err().to_string().contains("A070"));
            }
        }
        let c = Calibration::parse(GOOD, "c").unwrap();
        assert!(c.validate_length(0.09).unwrap_err().to_string().contains("A074"));
        c.validate_length(1.0).unwrap();
        assert!(Calibration::load(Path::new("/nonexistent/calibration.csv")).unwrap_err().to_string().contains("A067"));
    }
}
