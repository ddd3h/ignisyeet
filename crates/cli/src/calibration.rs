// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Calibration attachment and run provenance; raw table files remain unchanged.
use crate::config::Config;
use aero::{calibration::Calibration, AeroTable};
use anyhow::Result;
use serde_json::{json, Value};

pub fn load(cfg: &Config) -> Result<Option<Calibration>> {
    cfg.aero.calibration.as_deref().map(|p| Calibration::load(&cfg.resolve(p))).transpose()
}

pub fn apply(cfg: &Config, table: &mut AeroTable) -> Result<()> {
    if let Some(c) = load(cfg)? {
        table.set_calibration(c)?;
    }
    Ok(())
}

pub fn record(cfg: &Config, table: &AeroTable, summary: &mut Value) {
    if let (Some(file), Some(c)) = (&cfg.aero.calibration, table.calibration()) {
        let (mach_min, mach_max) = c.mach_range();
        let (lookups_below, lookups_above) = table.calibration_range_counts();
        summary["aero_calibration"] = json!({ "file": file, "hash": c.hash_hex(), "scope": c.scope(), "rows": c.rows().len(), "mach_min": mach_min, "mach_max": mach_max, "lookups_below": lookups_below, "lookups_above": lookups_above });
    }
}

pub fn warnings(table: &AeroTable) -> Vec<String> {
    let Some(c) = table.calibration() else { return Vec::new() };
    let (below, above) = table.calibration_range_counts();
    let (lo, hi) = c.mach_range();
    if below + above == 0 {
        return Vec::new();
    }
    vec![format!("[IY-O564] {} lookups outside the calibrated Mach range {lo}..{hi} ({below} below, {above} above): the edge correction is held; fitted to the reference, not a validation", below + above)]
}

pub fn scalar_warning(cfg: &Config, table: &AeroTable) -> Vec<String> {
    let mc = &cfg.dispersion.monte_carlo;
    let default = sim::MonteCarloConfig::default();
    if table.calibration().is_some()
        && mc.aero_uncertainty == sim::AeroUncertaintyMode::Scalar
        && mc.cn_scale == default.cn_scale
        && mc.ca_scale == default.ca_scale
    {
        vec!["[IY-O565] calibration does not reduce the default cn_scale/ca_scale spread; use an uncertainty table, see `ignisyeet calibrate`".into()]
    } else {
        Vec::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_tmp::TempDir;
    #[test]
    fn attachment_provenance_warning_and_unconfigured_absence() {
        let dir = TempDir::new("calibration_cli");
        let text = include_str!("../../../examples/sample.toml");
        let mut cfg = Config::from_value(toml::from_str(text).unwrap(), Some(&dir)).unwrap();
        let mut table =
            AeroTable::from_fn(aero::table::TableMeta { length: 1.0, machs: vec![0.0, 2.0], alphas_deg: vec![0.0, 10.0], ..Default::default() }, |_, _| {
                Default::default()
            });
        let mut sum = json!({});
        apply(&cfg, &mut table).unwrap();
        record(&cfg, &table, &mut sum);
        assert!(sum.get("aero_calibration").is_none());
        std::fs::write(dir.join("c.csv"), "# scope: own rocket\nmach,cn_factor,ca_factor,xcp_shift,source\n0.5,1.1,1.2,0,test\n1.5,1.1,1.2,0,test\n").unwrap();
        cfg.aero.calibration = Some("c.csv".into());
        apply(&cfg, &mut table).unwrap();
        assert!(warnings(&table).is_empty());
        table.probe(0.0, 0.0);
        table.lookup(0.0, 0.0);
        table.lookup6(2.0, 0.0, 0.0);
        record(&cfg, &table, &mut sum);
        let c = &sum["aero_calibration"];
        assert_eq!(c["file"], "c.csv");
        assert_eq!(c["scope"], "own rocket");
        assert_eq!(c["rows"], 2);
        assert_eq!(c["lookups_below"], 1);
        assert_eq!(c["lookups_above"], 1);
        assert!(warnings(&table)[0].contains("IY-O564"));
        assert!(scalar_warning(&cfg, &table)[0].contains("IY-O565"));
        cfg.dispersion.monte_carlo.cn_scale = 0.01;
        assert!(scalar_warning(&cfg, &table).is_empty());
    }
}
