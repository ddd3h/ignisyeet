// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
mod aero_quality;
mod aero_uncertainty;
mod calibrate;
mod calibration;
mod config;
mod gci;
mod kml;
mod outfile;
#[cfg(test)]
mod rans_defaults_tests;
mod report;
mod report_svg;
#[cfg(test)]
#[path = "../../../testutil/tmp.rs"]
mod test_tmp;
mod ui;
mod view;

use aero::{AeroModel, AeroOptions, AeroTable};
use anyhow::{Context, Result};
use clap::{Parser, Subcommand};
use config::Config;
use geom::{ExtractOptions, Geometry};
use serde::Serialize;
use sim::flight::Stability;
use sim::{Descent, Motor, Simulation, Summary};
use std::io::Write;
use std::path::{Path, PathBuf};
use ui::ui;
use view::Sub;

/// `--version` output; doubles as the Appropriate Legal Notice (GPLv3 section 7(b)). `IGNISYEET_COMMIT` is set by
/// `build.rs`: the commit of the sources, `-dirty` when they are modified, `unknown` when it cannot be established.
const LONG_VERSION: &str = concat!(
    env!("CARGO_PKG_VERSION"),
    " (commit ",
    env!("IGNISYEET_COMMIT"),
    ") \u{2014} Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke).\n",
    "License GPL-3.0-or-later: <https://www.gnu.org/licenses/>.\n",
    "This is free software; there is NO WARRANTY."
);

#[derive(Parser)]
#[command(
    name = "ignisyeet",
    display_name = "IgnisYeet",
    version,
    long_version = LONG_VERSION,
    about = "IgnisYeet by 西濱大将 (NISHIHAMA Daisuke): a rocket simulator that estimates aerodynamics from the rocket's CAD data, flies the rocket in 6 degrees of freedom, and computes the landing dispersion",
    after_help = "Opt-in calibration: --set aero.calibration=FILE for sim and dispersion. Fitted to a reference, not a validation; the table file stays raw.\n\nExit status: 0 success; 1 error (invalid configuration, missing input, failed step); 2 usage error; \
3 the run finished and wrote its outputs but the results are incomplete or not usable (a flight did not land within sim.max_time, dispersion cases/samples failed or did not land, or the rocket is statically UNSTABLE: smallest static margin below 0 cal, or its static stability could not be evaluated, see `stable` (null when unknown), `static_margin_min_cal` and `stability_unknown` in summary.json; a flight looked up the aero table beyond its Mach range (above or below) or its angle-of-attack range; a flight used, at 5 % of the maximum dynamic pressure or more, table nodes that depend on CFD cases that did not converge, see `aero_quality` in summary.json; for `cfd-gci`: a quantity has neither a GCI nor, with four or more levels, a least-squares uncertainty, because a gate failed; for `cfd-uncertainty`: a Mach number has no row). The last line on stderr names the reason with its code (IY-O0nn).\n\n\
Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke). License GPL-3.0-or-later: <https://www.gnu.org/licenses/>. This is free software; there is NO WARRANTY."
)]
struct Cli {
    /// Only print errors, warnings and the paths of the written files.
    #[arg(short, long, global = true)]
    quiet: bool,
    /// Do not draw progress bars and spinners (the styled summaries stay).
    #[arg(long, global = true)]
    no_progress: bool,
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Fit Mach-dependent corrections to a reference; reports leave-one-Mach-out error, not validation.
    Calibrate(calibrate::Args),
    /// Extract body profile and fins from the STL (writes geometry.json, profile.csv).
    Geom {
        config: PathBuf,
        #[command(flatten)]
        ov: ConfigArgs,
    },
    /// Build the aerodynamic coefficient table (cached; --force rebuilds).
    Aero {
        config: PathBuf,
        /// Rebuild the table even when the cached aero_table.csv matches the configuration (no effect for aero.method = "table").
        #[arg(long)]
        force: bool,
        #[command(flatten)]
        ov: ConfigArgs,
        #[command(flatten)]
        table: TableArg,
    },
    /// Run one 6-DoF flight with the configured wind (writes trajectory.csv, summary.json). Exits with status 3 when the rocket did not land within sim.max_time, is statically unstable (negative static margin) or its static stability could not be evaluated, the flight looked up the aero table beyond its Mach or angle-of-attack range, or it used table nodes of CFD cases that did not converge where the aerodynamics matter.
    Sim {
        config: PathBuf,
        /// Override the descent mode.
        #[arg(long, value_parser = parse_descent)]
        descent: Option<Descent>,
        #[command(flatten)]
        ov: ConfigArgs,
        #[command(flatten)]
        table: TableArg,
    },
    /// Landing dispersion: wind speed x direction grid (dispersion.csv) or Monte Carlo (dispersion_mc.csv, dispersion_summary.json). Exits with status 3 when any case or sample failed or did not land, the nominal flight or any case or sample is statically unstable or its static stability could not be evaluated, any run looked up the aero table beyond its Mach or angle-of-attack range, or any run used table nodes of CFD cases that did not converge where the aerodynamics matter.
    Dispersion {
        config: PathBuf,
        #[command(flatten)]
        ov: ConfigArgs,
        #[command(flatten)]
        table: TableArg,
    },
    /// Check that the CFD tools (SU2, MPI, gmsh) are installed and report their versions.
    CfdCheck {
        config: PathBuf,
        /// Also export the wall surface and build the volume mesh (reports node/cell counts and quality).
        #[arg(long)]
        mesh: bool,
    },
    /// Grid convergence index of finished CFD runs that differ only in aero.cfd.size_factor.
    ///
    /// Each DIR is the output directory of one `ignisyeet aero` run (three or more levels; build them with `--set aero.cfd.size_factor=...` and `--out`). The levels are ordered by size_factor, finest first. For every quantity and every three consecutive levels the observed order, the extrapolated value and the GCI are computed with the nominal refinement ratio (size_factor) and the measured one (cell counts), but only where the gates on the levels, the problem, the similarity of the meshes, the iterative error, monotone convergence, the order and the asymptotic range hold; otherwise the quantity is reported as `not computed` with the gate that failed. The reported GCI follows the conservative rule of Oberkampf and Roy (safety factor 1.25 where the observed order is within 10 % of 2, else 3 with the order limited to 0.5 to 2); the GCI of Celik et al. (2008, safety factor 1.25) is beside it for an observed order of 0.5 to 3. A reported GCI above 100 % of the value is flagged. With four or more levels the least-squares uncertainty of Eça and Hoekstra (2014) is computed beside it over all levels, gated by the levels, the problem, the similarity and the iterative error (it takes scattered, non-monotone data into account by itself); where both are computed, take the larger. The GCI is a conditional estimate of the discretisation error, not a bound. Prints a table; --out writes it as CSV and --json as JSON. Exits with status 3 when a quantity has neither estimate.
    CfdGci {
        #[arg(required = true, num_args = 3.., value_name = "DIR")]
        dirs: Vec<PathBuf>,
        /// Write one CSV row per quantity and triplet of levels, with every gate result and number.
        #[arg(long, value_name = "FILE")]
        out: Option<PathBuf>,
        /// Write the same results as JSON, with the gates of the levels.
        #[arg(long, value_name = "FILE")]
        json: Option<PathBuf>,
    },
    /// Write the aerodynamic uncertainty table (aero_uncertainty.csv) from the --json output of `cfd-gci`.
    ///
    /// For every Mach number at which an uncertainty of the normal-force slope (cna), of the axial force (ca_cfd) and of the centre of pressure (xcp_alpha0, xcp) is available, one row. The uncertainty U is the one cfd-gci prefers (`preferred_uncertainty`: the larger of the GCI of the three finest levels and, with four or more levels, the least-squares uncertainty); U is read as an expanded uncertainty of about 95 % (k = 2), whichever factor of safety produced it, so the standard deviation is U / 2, with the iterative uncertainty of the finest level added in quadrature, relative for cn_rel and ca_rel and in metres for xcp_abs; where several quantities of a family are available at a Mach number, the largest. A Mach number where a family has no uncertainty (a gate failed) gets no row and nothing is made up for it: they are listed and the command exits with status 3. Rows that rest on an unresolved relative uncertainty or a poor least-squares fit get a warning. The table is used by `dispersion.monte_carlo.aero_uncertainty = "table"`; put the file beside the aero table or name it with `aero_uncertainty_file`.
    CfdUncertainty {
        /// The file written by `ignisyeet cfd-gci DIR DIR DIR --json FILE`.
        #[arg(value_name = "GCI_JSON")]
        gci: PathBuf,
        /// Write the table to FILE (aero_uncertainty.csv).
        #[arg(long, value_name = "FILE", required = true)]
        out: PathBuf,
    },
    /// Write one self-contained HTML report (report.html) from the result files of an output directory. Reads files only; sections whose files are missing are left out.
    Report {
        config: PathBuf,
        /// Read the results from DIR instead of output.dir; a relative DIR is resolved from the current directory.
        #[arg(long, value_name = "DIR")]
        out: Option<PathBuf>,
        /// Write the report to FILE instead of <results directory>/report.html.
        #[arg(long, value_name = "FILE")]
        output: Option<PathBuf>,
        /// Do not embed the PNG files of plots/ in the report.
        #[arg(long)]
        no_plots: bool,
    },
    /// Write the built-in sample rocket as a binary STL in millimetres, nose towards +z.
    SampleStl { path: PathBuf },
}

/// Command-line changes of the configuration file.
#[derive(clap::Args, Clone, Default)]
struct ConfigArgs {
    /// Change a configuration key for this run, e.g. --set aero.calibration=FILE, --set wind.profile_mean_speed=15.6 or --set dispersion.mode=monte_carlo.
    /// KEY is the dotted TOML key path, VALUE a TOML value; a bare word that is not a TOML value is taken as a string (quote it, '"..."', when it would read as a number or boolean).
    /// Repeatable; applied before the configuration is checked (unknown keys and bad values are errors as in the file) and part of the config hash.
    /// Relative paths in values are resolved from the config file's directory.
    #[arg(long = "set", value_name = "KEY=VALUE", value_parser = config::parse_set_arg)]
    set: Vec<String>,
    /// Write the outputs to DIR instead of output.dir; a relative DIR is resolved from the current directory.
    #[arg(long, value_name = "DIR")]
    out: Option<PathBuf>,
}

impl ConfigArgs {
    fn overrides(&self) -> config::Overrides {
        config::Overrides { set: self.set.clone(), out: self.out.clone() }
    }
}

/// An aero table to reuse from another output directory.
#[derive(clap::Args, Clone, Default)]
struct TableArg {
    /// Reuse the aero table PATH (an aero_table.csv, or a directory containing one) built in another output directory, e.g. by `ignisyeet aero`.
    /// It must have been built for the same rocket and aero settings (the same cache key as this configuration), otherwise the run stops with an error.
    /// The table, its JSON sidecar and the geometry files next to it are copied to the output directory. Not for aero.method = "table".
    #[arg(long, value_name = "PATH")]
    aero_table: Option<PathBuf>,
}

fn parse_descent(s: &str) -> Result<Descent, String> {
    match s {
        "ballistic" => Ok(Descent::Ballistic),
        "parachute" => Ok(Descent::Parachute),
        _ => Err("[IY-O040] expected 'ballistic' or 'parachute'".into()),
    }
}

/// Loads the config with the command-line overrides, prints the loader warnings and applies its
/// `[resources]` (thread pools, priority, memory budget).
fn load_config(path: &Path, ov: &ConfigArgs, table: &TableArg) -> Result<Config> {
    let mut cfg = Config::load_with(path, &ov.overrides())?;
    cfg.aero_table_source = table.aero_table.clone();
    print_warnings(&cfg.load_warnings);
    apply_resources(&cfg.resources.resolve());
    Ok(cfg)
}

fn apply_resources(r: &config::Resolved) {
    if let Some(w) = &r.warning {
        match ui().mode {
            ui::Mode::Quiet => eprintln!("{}", ui::warning_line(w)),
            _ => ui().warn(w),
        }
    }
    // Must run before any rayon use; an already-built pool (tests) is left alone.
    let _ = rayon::ThreadPoolBuilder::new().num_threads(r.threads).build_global();
    panel::set_parallelism(r.threads);
    panel::set_memory_limit(r.memory_bytes);
    if r.nice > 0 {
        set_nice(r.nice);
    }
}

#[cfg(unix)]
fn set_nice(nice: i32) {
    // SAFETY: plain syscall; children (SU2, mpirun, gmsh) inherit the priority.
    let rc = unsafe { libc::setpriority(libc::PRIO_PROCESS, 0, nice) };
    if rc != 0 {
        ui().warn(format!("[IY-O542] resources.nice = {nice} could not be applied: {}", std::io::Error::last_os_error()));
    }
}

#[cfg(not(unix))]
fn set_nice(_nice: i32) {
    ui().warn("[IY-O543] resources.nice is ignored on this platform");
}

fn cfd_budget(cfg: &Config) -> cfd::ResourceBudget {
    let r = cfg.resources.resolve();
    cfd::ResourceBudget { threads: r.threads, memory_bytes: r.memory_bytes }
}

/// Exit status of a run that finished and wrote its outputs but whose results are incomplete.
const EXIT_INCOMPLETE: i32 = 3;

/// Start of the exit-status-3 message of results that must not be used (a statically unstable flight, aero
/// lookups beyond the table's angle range).
const NOT_USABLE: &str = "RESULTS NOT USABLE";

/// " at t = 3.10 s, Mach 0.85": where the smallest static margin of the flight occurred (empty when unknown).
fn margin_location(s: &Summary) -> String {
    if s.static_margin_min_t.is_finite() && s.static_margin_min_mach.is_finite() {
        format!(" at t = {:.2} s, Mach {:.2}", s.static_margin_min_t, s.static_margin_min_mach)
    } else {
        String::new()
    }
}

/// The exit-status-3 message of a statically unstable flight, or of one whose static stability could not be
/// evaluated (None when it is stable).
fn stability_reason(s: &Summary) -> Option<String> {
    match s.stability() {
        Stability::Stable => None,
        Stability::Unstable(m) => {
            Some(format!("{NOT_USABLE}: [IY-O020] the rocket is statically UNSTABLE (min static margin {m:.2} cal{})", margin_location(s)))
        }
        Stability::Unknown(why) => Some(format!("{NOT_USABLE}: [IY-O021] static stability could not be evaluated ({why})")),
    }
}

fn main() {
    let r = run();
    outfile::unlock_all();
    if let Err(e) = r {
        eprintln!("{}", ui::error_report(&e));
        std::process::exit(1);
    }
}

fn run() -> Result<()> {
    let cli = Cli::parse();
    ui::init(cli.quiet, cli.no_progress);
    let mut incomplete: Option<String> = None;
    // Configuration of a finished geom/aero/sim/dispersion run, for the report written by `output.html`.
    let mut auto_report: Option<(Config, PathBuf)> = None;
    match cli.cmd {
        Cmd::Geom { config, ov } => {
            let cfg = load_config(&config, &ov, &TableArg::default())?;
            outfile::lock_dir(&cfg.out_dir())?;
            begin(&cfg, &config, Sub::Geom);
            let step = ui().step("Extracting geometry");
            let g = geometry(&cfg)?;
            let files = write_geometry(&cfg, &g)?;
            step.done(&view::geometry_detail(&g));
            show_geometry(&g, true);
            if ui().plain() {
                for f in &files {
                    println!("  -> {}", f.display());
                }
            }
            let mut w = g.warnings.clone();
            w.extend(size_warnings(&cfg, g.length, 2.0 * g.ref_radius));
            print_warnings(&w);
            auto_report = Some((cfg, config));
        }
        Cmd::Aero { config, force, ov, table } => {
            let cfg = load_config(&config, &ov, &table)?;
            outfile::lock_dir(&cfg.out_dir())?;
            begin(&cfg, &config, Sub::Aero);
            let t = aero_table_for(&cfg, force, Sub::Aero)?;
            print_warnings(&grid_warnings(&cfg));
            print_warnings(&quality_map_warning(&t).into_iter().collect::<Vec<_>>());
            auto_report = Some((cfg, config));
        }
        Cmd::Sim { config, descent, ov, table } => {
            let cfg = load_config(&config, &ov, &table)?;
            outfile::lock_dir(&cfg.out_dir())?;
            check_descent_override(&cfg, descent)?;
            begin(&cfg, &config, Sub::Sim);
            incomplete = match run_sim(&cfg, descent) {
                Ok(i) => i,
                Err(e) => {
                    sim_failed(&cfg, &e);
                    return Err(e);
                }
            };
            auto_report = Some((cfg, config));
        }
        Cmd::Dispersion { config, ov, table } => {
            let cfg = load_config(&config, &ov, &table)?;
            outfile::lock_dir(&cfg.out_dir())?;
            begin(&cfg, &config, Sub::Dispersion);
            remove_stale_dispersion_outputs(&cfg);
            incomplete = run_dispersion(&cfg)?;
            auto_report = Some((cfg, config));
        }
        Cmd::CfdCheck { config, mesh } => {
            let cfg = load_config(&config, &ConfigArgs::default(), &TableArg::default())?;
            outfile::lock_dir(&cfg.out_dir())?;
            return cfd_check(&cfg, &config, mesh);
        }
        Cmd::Calibrate(args) => calibrate::run(args)?,
        Cmd::CfdGci { dirs, out, json } => {
            incomplete = gci::run(&dirs, out.as_deref(), json.as_deref())?;
        }
        Cmd::CfdUncertainty { gci, out } => {
            incomplete = aero_uncertainty::run(&gci, &out)?;
        }
        Cmd::Report { config, out, output, no_plots } => {
            let ov = ConfigArgs { set: Vec::new(), out };
            let cfg = load_config(&config, &ov, &TableArg::default())?;
            run_report(&cfg, &config, output.as_deref(), !no_plots, false)?;
        }
        Cmd::SampleStl { path } => {
            let tris: Vec<_> = geom::sample::SampleRocket::default().mesh().iter().map(|t| t.map(|v| geom::Vec3::new(v.y, v.z, -v.x) * 1000.0)).collect();
            geom::stl::write_stl_binary(&path, &tris)?;
            if ui().mode != ui::Mode::Quiet {
                println!("wrote {} ({} triangles)", path.display(), tris.len());
            } else {
                println!("{}", path.display());
            }
            return Ok(());
        }
    }
    if let Some((cfg, config)) = &auto_report {
        write_auto_report(cfg, config);
    }
    ui().finish();
    if let Some(why) = incomplete {
        if why.starts_with(NOT_USABLE) {
            eprintln!("ignisyeet: {why} (exit status {EXIT_INCOMPLETE})");
        } else {
            eprintln!("ignisyeet: INCOMPLETE RESULTS: {why} (exit status {EXIT_INCOMPLETE})");
        }
        outfile::unlock_all();
        std::process::exit(EXIT_INCOMPLETE);
    }
    Ok(())
}

/// `SOURCE_DATE_EPOCH` when it is set to a number (reproducible builds), otherwise the current time.
fn report_epoch() -> u64 {
    std::env::var("SOURCE_DATE_EPOCH")
        .ok()
        .and_then(|v| v.trim().parse::<u64>().ok())
        .unwrap_or_else(|| std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |d| d.as_secs()))
}

/// The report that `output.html = true` adds to the end of a geom, aero, sim or dispersion run. A failure to
/// write it is a warning: the results of the run are already on disk.
fn write_auto_report(cfg: &Config, config_path: &Path) {
    if !cfg.output.html {
        return;
    }
    if let Err(e) = run_report(cfg, config_path, None, true, true) {
        print_warnings(&[format!("[IY-O546] report.html could not be written: {e:#}")]);
    }
}

/// `ignisyeet report`: reads the result files of the output directory and writes the HTML report. With `auto`
/// (the report of `output.html`) the file is announced like the other outputs of the run instead.
fn run_report(cfg: &Config, config_path: &Path, output: Option<&Path>, embed_plots: bool, auto: bool) -> Result<()> {
    let dir = cfg.out_dir();
    report::check_dir(&dir)?;
    outfile::lock_dir(&dir)?;
    let path = output.map(Path::to_path_buf).unwrap_or_else(|| dir.join("report.html"));
    let report_dir = path.parent().filter(|p| !p.as_os_str().is_empty()).map(Path::to_path_buf).unwrap_or_else(|| PathBuf::from("."));
    let same = |a: &Path, b: &Path| a == b || matches!((a.canonicalize(), b.canonicalize()), (Ok(x), Ok(y)) if x == y);
    let ctx = report::Context {
        config_path,
        version: env!("CARGO_PKG_VERSION"),
        epoch: report_epoch(),
        hashes: report::Hashes {
            flight: run_hash(cfg, RunKind::Flight),
            wind_grid: run_hash(cfg, RunKind::WindGrid),
            monte_carlo: run_hash(cfg, RunKind::MonteCarlo),
        },
        motor: load_motor(cfg).ok().map(|m| report::MotorInfo {
            name: m.name.clone(),
            total_impulse: m.total_impulse(),
            burn_time: m.burn_time(),
            propellant_mass: m.propellant_mass,
        }),
        report_dir: if same(&report_dir, &dir) { dir.clone() } else { report_dir },
        dir,
        embed_plots,
    };
    let r = report::build(cfg, &ctx)?;
    if let Some(parent) = path.parent().filter(|p| !p.as_os_str().is_empty()) {
        std::fs::create_dir_all(parent).with_context(|| format!("[IY-O030] cannot create {}", parent.display()))?;
    }
    outfile::write(&path, r.html.as_bytes())?;
    if auto {
        ui().record(&path);
        if ui().plain() {
            println!("  -> {}", path.display());
        }
    } else if ui().mode == ui::Mode::Quiet {
        println!("{}", path.display());
    } else {
        println!("  -> {} ({} sections, {:.0} kB)", path.display(), r.sections.len(), r.html.len() as f64 / 1024.0);
    }
    if !r.mismatches.is_empty() {
        print_warnings(&[format!(
            "[IY-O545] the configuration has changed since the results were computed: {}; the report shows the current configuration next to the older results",
            r.mismatches.join("; ")
        )]);
    }
    Ok(())
}

/// Banner and configuration summary (rich mode only).
fn begin(cfg: &Config, config_path: &Path, sub: Sub) {
    if ui().plain() {
        let r = cfg.resources.resolve();
        let mem = r.memory_bytes.map(|b| format!("{:.1} GB", b as f64 / 1e9)).unwrap_or_else(|| "available memory".into());
        println!("Resources: threads {} of {} available, memory {mem}, nice {}", r.threads, r.available, r.nice);
    }
    if !ui().rich() {
        return;
    }
    ui().banner();
    let motor = if matches!(sub, Sub::Sim | Sub::Dispersion) { load_motor(cfg).ok() } else { None };
    ui().print_panel(&view::config_panel(cfg, config_path, sub, motor.as_ref()));
    println!();
}

/// `v` with at least `decimals` decimals, and as many more as it takes for the printed number to lie on the
/// same side of `limit` as `v` does (1.4977 against 1.5 prints as 1.498, not 1.50), so a warning never
/// shows a value that looks equal to its threshold. A value equal to the limit is printed plainly.
fn fmt_vs(v: f64, limit: f64, decimals: usize) -> String {
    let plain = format!("{v:.decimals$}");
    if !v.is_finite() || v == limit {
        return plain;
    }
    let ok = |t: &str| t.parse::<f64>().is_ok_and(|p| if v < limit { p < limit } else { p > limit });
    (decimals..=decimals + 8).map(|d| format!("{v:.d$}")).find(|t| ok(t)).unwrap_or_else(|| format!("{v}"))
}

/// Prints sanity warnings in every output mode (stdout in plain and rich mode, stderr in quiet mode).
fn print_warnings(warnings: &[String]) {
    for w in warnings {
        match ui().mode {
            ui::Mode::Quiet => eprintln!("{}", ui::warning_line(w)),
            _ => ui().warn(w),
        }
    }
}

/// Plausibility findings of the last geometry extraction of this process.
static GEOMETRY_WARNINGS: std::sync::Mutex<Option<Vec<String>>> = std::sync::Mutex::new(None);

/// Geometry findings for the current run: those of an extraction made in this process, otherwise those
/// stored in the geometry.json next to the cached aero table (none for an external table).
fn geometry_warnings(cfg: &Config) -> Vec<String> {
    if let Some(w) = GEOMETRY_WARNINGS.lock().unwrap().clone() {
        return w;
    }
    stored_geometry_warnings(cfg)
}

fn stored_geometry_warnings(cfg: &Config) -> Vec<String> {
    if cfg.aero.method == config::AeroMethod::Table {
        return Vec::new();
    }
    let text = std::fs::read_to_string(cfg.out_dir().join("geometry.json")).ok();
    let json = text.and_then(|t| serde_json::from_str::<serde_json::Value>(&t).ok());
    json.and_then(|j| j.get("warnings").cloned()).and_then(|w| serde_json::from_value(w).ok()).unwrap_or_default()
}

/// One way the lookups left the table's range: the exit-status-3 code of the reason and the code of its companion
/// entry in the `warnings` array.
struct RangeFinding {
    exit: &'static str,
    warn: &'static str,
    /// The text after the code.
    body: String,
}

impl RangeFinding {
    /// The exit-status-3 message.
    fn reason(&self) -> String {
        format!("{NOT_USABLE}: [{}] {}", self.exit, self.body)
    }

    /// The entry of the `warnings` array.
    fn warning(&self) -> String {
        format!("[{}] {} (exit status 3, {})", self.warn, self.body, self.exit)
    }
}

fn mach_range_findings(s: &aero::table::OutOfRangeStats, mach_min: f64, mach_max: f64) -> Vec<RangeFinding> {
    let mut parts = Vec::new();
    if s.mach_above > 0 {
        let need = (s.max_mach * 10.0).ceil() / 10.0;
        parts.push(RangeFinding {
            exit: "IY-O022",
            warn: "IY-O547",
            body: format!(
                "{} of {} lookups beyond the aero table's Mach range (max Mach {} > mach_max {mach_max:.2}): coefficients are held at the edge; build the table up to at least Mach {need:.1}",
                s.mach_above,
                s.lookups,
                fmt_vs(s.max_mach, mach_max, 2)
            ),
        });
    }
    if s.mach_below > 0 {
        parts.push(RangeFinding {
            exit: "IY-O023",
            warn: "IY-O548",
            body: format!(
                "{} of {} lookups below the aero table's Mach range (first Mach {mach_min:.2}): coefficients are held at the edge; build the table down to Mach 0",
                s.mach_below, s.lookups
            ),
        });
    }
    parts
}

/// The exit-status-3 message when aero lookups went beyond the table's Mach range (`mach_max` is the last
/// Mach of the table, `mach_min` the first): the coefficients are held at the edge, which for a table that
/// stops below the flight Mach number changes the drag and the stability of the whole ascent.
fn mach_range_reason(s: &aero::table::OutOfRangeStats, mach_min: f64, mach_max: f64) -> Option<String> {
    let parts: Vec<String> = mach_range_findings(s, mach_min, mach_max).iter().map(RangeFinding::reason).collect();
    (!parts.is_empty()).then(|| parts.join("; "))
}

/// The combined range reason (angle and Mach) of a table's lookup statistics.
fn range_reason(s: &aero::table::OutOfRangeStats, t: &aero::AeroTable) -> Option<String> {
    let (lo, hi) = (t.meta.machs.first().copied().unwrap_or(0.0), t.meta.machs.last().copied().unwrap_or(0.0));
    let parts: Vec<String> = [angle_range_reason(s, table_alpha_max(t)), mach_range_reason(s, lo, hi)].into_iter().flatten().collect();
    (!parts.is_empty()).then(|| parts.join("; "))
}

/// The entries of the `warnings` array for the lookups that left the table's range (the companions of
/// [`range_reason`]: `IY-O549` for the angle range, `IY-O547` / `IY-O548` for the Mach range).
fn range_warnings(s: &aero::table::OutOfRangeStats, t: &aero::AeroTable) -> Vec<String> {
    let (lo, hi) = (t.meta.machs.first().copied().unwrap_or(0.0), t.meta.machs.last().copied().unwrap_or(0.0));
    angle_range_finding(s, table_alpha_max(t)).into_iter().chain(mach_range_findings(s, lo, hi)).map(|f| f.warning()).collect()
}

fn angle_range_finding(s: &aero::table::OutOfRangeStats, alpha_max: f64) -> Option<RangeFinding> {
    (s.angle_beyond > 0).then(|| {
        let fix = if alpha_max < 90.0 { "build the table up to 90 deg" } else { "build the table up to 180 deg (aero.alpha_max_deg)" };
        RangeFinding {
            exit: "IY-O024",
            warn: "IY-O549",
            body: format!(
                "{} of {} lookups beyond the aero table's angle range (max |alpha| {:.1} deg > alpha_max {alpha_max:.1} deg): the descent uses extrapolated coefficients; {fix}",
                s.angle_beyond, s.lookups, s.max_abs_alpha_deg
            ),
        }
    })
}

/// The exit-status-3 message when aero lookups went beyond the table's angle range (`alpha_max` \[deg\], the
/// last angle of the table): those coefficients are extrapolated, which can create an artificial trim at a
/// large angle of attack and change a ballistic descent completely.
fn angle_range_reason(s: &aero::table::OutOfRangeStats, alpha_max: f64) -> Option<String> {
    angle_range_finding(s, alpha_max).map(|f| f.reason())
}

/// Largest angle of attack \[deg\] of a table.
fn table_alpha_max(t: &aero::AeroTable) -> f64 {
    t.meta.alphas_deg.last().copied().unwrap_or(0.0)
}

/// The `aero_table_range` object of summary.json.
fn aero_range_json(s: &aero::table::OutOfRangeStats) -> serde_json::Value {
    serde_json::json!({
        "lookups": s.lookups,
        "mach_below": s.mach_below,
        "mach_above": s.mach_above,
        "angle_beyond": s.angle_beyond,
        "max_mach": s.max_mach,
        "max_abs_alpha_deg": s.max_abs_alpha_deg,
        "out_of_range": s.any(),
        // False when lookups went beyond the angle range: the run exits with status 3 (RESULTS NOT USABLE).
        "angles_in_range": s.angle_beyond == 0,
        // False when lookups went beyond the Mach range: the run exits with status 3 as well.
        "machs_in_range": s.mach_below + s.mach_above == 0,
    })
}

/// Plausible size range of a rocket body; outside it the length unit (`rocket.stl_scale`, `rocket.cad_unit`) is most likely wrong.
const LENGTH_RANGE: (f64, f64) = (0.1, 20.0);
const DIAMETER_RANGE: (f64, f64) = (0.005, 3.0);

/// Warnings about the size of the body (`length`, `diameter` in metres).
/// Mach step [-] and angle-of-attack step \[deg\] of the aero table above which the grid is reported as coarse.
const COARSE_MACH_STEP: f64 = 0.1;
const COARSE_ALPHA_STEP_DEG: f64 = 5.0;

/// Warnings for a coarse aero table grid (the coefficients are interpolated linearly between the rows); none
/// for an external table, whose grid is its own.
fn grid_warnings(cfg: &Config) -> Vec<String> {
    let a = &cfg.aero;
    let mut w = Vec::new();
    if a.method == config::AeroMethod::Table {
        return w;
    }
    let general_barrowman = a.table_kind == aero::table::TableKind::General && a.method == config::AeroMethod::Barrowman;
    let (key, step) = if general_barrowman { ("aero.general_mach_step", a.general_mach_step) } else { ("aero.mach_step", a.mach_step) };
    if step > COARSE_MACH_STEP {
        w.push(format!(
            "[IY-O500] {key} = {step} is coarse (> {COARSE_MACH_STEP}): the coefficients are interpolated linearly between the Mach rows, which smooths over the transonic drag rise and shifts the apogee (0.02 is typical)"
        ));
    }
    if a.alpha_step_deg > COARSE_ALPHA_STEP_DEG {
        w.push(format!(
            "[IY-O501] aero.alpha_step_deg = {} is coarse (> {COARSE_ALPHA_STEP_DEG} deg): the normal force and centre of pressure are interpolated linearly between the rows (1 deg is typical)",
            a.alpha_step_deg
        ));
    }
    w
}

/// The key that sets the length unit of the rocket geometry.
fn unit_name(cfg: &Config) -> &'static str {
    if cfg.rocket.cad.is_some() {
        "rocket.cad_unit"
    } else {
        "rocket.stl_scale"
    }
}

/// [`unit_name`] with its value, for the hints of the size checks.
fn unit_key(cfg: &Config) -> String {
    if cfg.rocket.cad.is_some() {
        format!("rocket.cad_unit (now \"{}\"; \"auto\" is the unit the file declares)", format!("{:?}", cfg.rocket.cad_unit).to_lowercase())
    } else {
        format!("rocket.stl_scale (now {}; 0.001 converts millimetres to metres)", cfg.rocket.stl_scale)
    }
}

fn size_warnings(cfg: &Config, length: f64, diameter: f64) -> Vec<String> {
    let mut w = Vec::new();
    if !(LENGTH_RANGE.0..=LENGTH_RANGE.1).contains(&length) {
        w.push(format!("[IY-O502] body length {length:.4} m is outside the plausible {}-{} m range: check {}", LENGTH_RANGE.0, LENGTH_RANGE.1, unit_key(cfg)));
    }
    if !(DIAMETER_RANGE.0..=DIAMETER_RANGE.1).contains(&diameter) {
        w.push(format!(
            "[IY-O503] body diameter {diameter:.4} m is outside the plausible {}-{} m range: check {}",
            DIAMETER_RANGE.0,
            DIAMETER_RANGE.1,
            unit_key(cfg)
        ));
    }
    w
}

/// Height above ground up to which the power-law and log wind profiles are meaningful \[m\].
const WIND_VALID_HEIGHT: f64 = 1000.0;

/// Warnings about the flight itself: static margin, centre of pressure, wind-model validity, no landing.
/// Smallest static margin of the flight including the rail-exit value \[cal\] (NaN when none is finite).
pub(crate) fn static_margin_min(s: &Summary) -> f64 {
    s.static_margin_min()
}

fn flight_warnings(cfg: &Config, s: &Summary) -> Vec<String> {
    flight_warnings_at(cfg, s, None)
}

/// [`flight_warnings`] for a run whose largest reference wind speed is `wind_speed` [m/s] (None: the configured
/// wind as flown; see [`rail_exit_warnings_at`]): the extrapolation of the wind profile only matters when there is wind.
fn flight_warnings_at(cfg: &Config, s: &Summary, wind_speed: Option<f64>) -> Vec<String> {
    let mut w = Vec::new();
    if !s.landed() {
        w.push(format!(
            "[IY-O504] THE FLIGHT DID NOT LAND within sim.max_time = {} s: there is no landing point; raise sim.max_time or check the descent (parachute, drag area, launch angle)",
            cfg.sim.max_time
        ));
    }
    if let Stability::Unknown(why) = s.stability() {
        w.push(format!("[IY-O505] static stability could not be evaluated ({why}): the results are not usable until it is"));
    }
    let m = s.static_margin_min();
    if m.is_finite() {
        let at = margin_location(s);
        if m < 0.0 {
            w.push(format!(
                "[IY-O506] static margin {} cal{at} is negative: the centre of pressure is forward of the CG, the rocket is UNSTABLE",
                fmt_vs(m, 0.0, 2)
            ));
        } else if m < 1.0 {
            w.push(format!("[IY-O507] minimum static margin {} cal{at} is below 1.0 cal: low static margin", fmt_vs(m, 1.0, 2)));
        } else if m < 1.5 {
            w.push(format!("[IY-O508] minimum static margin {} cal{at} is below the recommended 1.5 cal (marginal)", fmt_vs(m, 1.5, 2)));
        }
    }
    if s.descent == Descent::Ballistic && s.fell_broadside() {
        w.push(format!(
            "[IY-O509] the ballistic descent fell broadside (angle of attack 60 to 120 deg for {:.0} s): the landing depends on the large-angle aerodynamics, which are not validated",
            s.broadside_time
        ));
    }
    if let Some(u) = &s.unstable_angle {
        w.push(format!(
            "[IY-O572] the ascent passed angles of attack where the coefficient table is statically unstable: first at t = {:.2} s ({:.0} deg, Mach {:.2}{}), {:.2} s in all, static margin at the flown angle down to {:.2} cal at {:.0} deg; the small-angle static margin does not describe this flight, which depends on the large-angle coefficients (not validated)",
            u.t,
            u.alpha_deg,
            u.mach,
            if u.powered { ", motor burning" } else { "" },
            u.duration,
            u.min_margin_cal,
            u.min_margin_alpha_deg
        ));
    }
    if let Some(r) = &s.roll_resonance {
        w.push(format!(
            "[IY-O510] roll resonance: the roll rate crosses the resonance rate of the pitch oscillation ({:.1} rad/s) at t = {:.2} s, Mach {:.2}{}; the lateral CG offset, thrust misalignment or asymmetric aero moment can amplify the angle of attack there",
            r.frequency,
            r.t,
            r.mach,
            if r.crossings > 1 { format!(" ({} crossings)", r.crossings) } else { String::new() }
        ));
    }
    w.extend(rail_exit_warnings_at(cfg, s, wind_speed));
    let rec = &cfg.recovery;
    if let (true, Some(_), Some(m)) = (rec.enabled, rec.main_cd_s, rec.main_altitude) {
        if s.apogee.is_finite() && m >= s.apogee {
            w.push(format!(
                "[IY-O511] recovery.main_altitude = {m} m is above the apogee ({} m): the main opens together with the drogue",
                fmt_vs(s.apogee, m, 0)
            ));
        }
    }
    let wind = &cfg.wind;
    if wind.model == sim::WindModel::Profile {
        if let Some((bottom, top, _)) = wind_profile_extent(cfg) {
            if s.apogee > top {
                w.push(format!(
                    "[IY-O512] apogee {} m is above the top of the wind profile ({top:.0} m): the wind above {top:.0} m is held at the top value",
                    fmt_vs(s.apogee, top, 0)
                ));
            }
            if bottom > 0.0 {
                w.push(format!("[IY-O513] the wind profile starts at {bottom:.0} m: the wind below is held at the lowest row"));
            }
        }
    }
    w.extend(parachute_warnings(cfg, s));
    // the profile model takes its speed from the table, not from wind.speed
    let wind_speed = if wind.model == sim::WindModel::Profile { s.wind_speed } else { wind_speed.unwrap_or(wind.speed) };
    if matches!(wind.model, sim::WindModel::Power | sim::WindModel::Log) && wind_speed != 0.0 && s.apogee > WIND_VALID_HEIGHT {
        w.push(format!(
            "[IY-O514] apogee {} m is above {WIND_VALID_HEIGHT:.0} m, the validity height of the {:?} wind profile: the profile is extrapolated there, and wind.speed = {} m/s is the speed at wind.ref_height = {} m, so the winds aloft and the landing point are model-dependent",
            fmt_vs(s.apogee, WIND_VALID_HEIGHT, 0), wind.model, wind.speed, wind.ref_height
        ));
    }
    w
}

/// Rail exit speed [m/s] below which the launch is reported as too slow.
const MIN_RAIL_EXIT_SPEED: f64 = 15.0;
/// Wind angle of attack \[deg\] at rail exit above which the launch is reported as wind-sensitive.
const MAX_RAIL_EXIT_WIND_ALPHA_DEG: f64 = 15.0;

/// Warnings about the rail exit of a flight: a speed below 15 m/s, or a wind angle of attack
/// atan(wind speed at the rail-exit height / rail exit speed) above 15 degrees (the configured wind).
#[cfg(test)]
fn rail_exit_warnings(cfg: &Config, s: &Summary) -> Vec<String> {
    rail_exit_warnings_at(cfg, s, None)
}

/// `rail_exit_warnings` for the reference wind speed `wind_speed` [m/s] (the largest wind-grid speed, or the
/// nominal speed plus two sigma for Monte Carlo, see [`reference_wind_speed`]); None: the configured wind as flown.
/// The reference wind is the configured wind with that speed as the dispersion cases fly it
/// ([`sim::Wind::with_speed_direction`]): a wind profile is scaled to that mean speed.
fn rail_exit_warnings_at(cfg: &Config, s: &Summary, wind_speed: Option<f64>) -> Vec<String> {
    let mut w = Vec::new();
    let v = s.rail_exit_speed;
    if !(v.is_finite() && v > 0.0) {
        return w;
    }
    if v < MIN_RAIL_EXIT_SPEED {
        w.push(format!(
            "[IY-O515] rail exit speed {} m/s is below {MIN_RAIL_EXIT_SPEED:.0} m/s: the fins have little authority at rail exit and the rocket is easily blown off the rail line; use a longer rail or a higher thrust-to-weight ratio",
            fmt_vs(v, MIN_RAIL_EXIT_SPEED, 1)
        ));
    }
    let h = cfg.launch.rail_length * cfg.launch.elevation_deg.to_radians().sin();
    let wind = sim::Wind::from_config(&cfg.wind_config()).and_then(|w| match wind_speed {
        Some(v) if v != w.speed => w.with_speed_direction(v, w.direction_deg),
        _ => Ok(w),
    });
    if let Ok(wind) = wind {
        let u = wind.at(h);
        let wind_speed = u.x.hypot(u.y);
        let alpha = wind_speed.atan2(v).to_degrees();
        if alpha > MAX_RAIL_EXIT_WIND_ALPHA_DEG {
            w.push(format!(
                "[IY-O516] the wind angle of attack at rail exit is {} deg (wind {wind_speed:.1} m/s at {h:.1} m, rail exit speed {v:.1} m/s), above {MAX_RAIL_EXIT_WIND_ALPHA_DEG:.0} deg: the rocket will weathercock strongly off the rail",
                fmt_vs(alpha, MAX_RAIL_EXIT_WIND_ALPHA_DEG, 1)
            ));
        }
    }
    w
}

/// The thrust-line check of a flight with the apogee `apogee` \[m\]: the smallest and the largest relative apogee change
/// when the thrust line is tilted by `tilt_deg` (`sim.thrust_line_check.tilt_deg`) more, towards each of the four
/// directions fixed on the rail (+y_b, +z_b, -y_b, -z_b at `launch.roll_deg = 0`, so pitch up, pitch down and both
/// sides), on top of the configured misalignment. Each case is the configured flight flown ballistic to its landing
/// without samples (the descent does not change the apogee). None when the apogee is not positive or a case fails.
fn thrust_line_check(simu: &Simulation, apogee: f64, tilt_deg: f64) -> Option<[f64; 2]> {
    if !(apogee.is_finite() && apogee > 0.0) {
        return None;
    }
    let mut range = [f64::INFINITY, f64::NEG_INFINITY];
    for k in 0..4 {
        // A body azimuth phi measured from the rolled +y_b is phi + roll from the unrolled one.
        let (sp, cp) = (90.0 * f64::from(k) - simu.launch.roll_deg).to_radians().sin_cos();
        let mut s = simu.clone();
        s.thrust_line = s.thrust_line.with_added_tilt(tilt_deg * cp, tilt_deg * sp);
        let change = s.run(Descent::Ballistic, false).ok()?.summary.apogee / apogee - 1.0;
        if !change.is_finite() {
            return None;
        }
        range = [range[0].min(change), range[1].max(change)];
    }
    Some(range)
}

/// The thrust-line check of `sim` as configured: None when `sim.thrust_line_check.enabled = false`.
fn configured_thrust_line_check(cfg: &Config, simu: &Simulation, apogee: f64) -> Option<[f64; 2]> {
    let c = &cfg.sim.thrust_line_check;
    if c.enabled {
        thrust_line_check(simu, apogee, c.tilt_deg)
    } else {
        None
    }
}

/// The warning of the thrust-line check when the largest apogee change exceeds `c.warn_percent`.
fn thrust_line_warning(range: Option<[f64; 2]>, c: &config::ThrustLineCheckCfg) -> Option<String> {
    let [lo, hi] = range?;
    (100.0 * lo.abs().max(hi.abs()) > c.warn_percent).then(|| {
        format!(
            "[IY-O569] a thrust-line tilt of {} deg changes the apogee by {:+.1} to {:+.1} % (pitch up, pitch down and both sides), more than {} %: the flight is sensitive to the thrust line and to other disturbances near the rail exit, which the simulation does not fly; check the motor mount, raise the rail exit speed or the static margin, or spread dispersion.monte_carlo.thrust_misalignment_deg",
            c.tilt_deg,
            100.0 * lo,
            100.0 * hi,
            c.warn_percent
        )
    })
}

/// `thrust_line_check` of summary.json: the tilt \[deg\] and the smallest and largest relative apogee change, or null
/// (the check is off, the apogee is not positive or a tilted flight failed).
fn thrust_line_json(range: Option<[f64; 2]>, tilt_deg: f64) -> serde_json::Value {
    range.map_or(serde_json::Value::Null, |[lo, hi]| serde_json::json!({ "tilt_deg": tilt_deg, "apogee_change_min": lo, "apogee_change_max": hi }))
}

/// The warning of a flight with research disturbances (`[research]`).
fn research_warning(r: &sim::Research) -> String {
    let (forces, moments, roll) = r.counts();
    let n = |k: usize, one: &str, many: &str| format!("{k} {}", if k == 1 { one } else { many });
    let mut parts = Vec::new();
    if forces > 0 {
        parts.push(n(forces, "force", "forces"));
    }
    if moments > 0 {
        parts.push(n(moments, "moment", "moments"));
    }
    if roll {
        parts.push("the roll-rate tracking".to_string());
    }
    let what = if parts.is_empty() { "no disturbance acts".to_string() } else { format!("{} act", parts.join(", ")) };
    format!(
        "[IY-O570] research mode ([research]): {what} on the flight; the results are a study of these disturbances, not a prediction of the configured rocket"
    )
}

/// `research` of summary.json: what each research load and the roll tracking did.
fn research_json(records: &[sim::ResearchRecord]) -> serde_json::Value {
    serde_json::json!({ "entries": records })
}

/// Landing speed [m/s] above which a parachute descent is reported as too fast.
const MAX_PARACHUTE_LANDING_SPEED: f64 = 15.0;

/// Warnings about the parachute of a parachute-descent run that landed: it never deployed before
/// landing, or the descent speed at landing is high.
fn parachute_warnings(cfg: &Config, s: &Summary) -> Vec<String> {
    let mut w = Vec::new();
    if !(cfg.recovery.enabled && s.descent == Descent::Parachute) {
        return w;
    }
    let dual = cfg.recovery.main_cd_s.is_some() && cfg.recovery.main_altitude.is_some();
    let first = if dual { "drogue" } else { "parachute" };
    if let (Some(d), Some(t)) = (s.deploy_delayed, s.drogue_deploy_time) {
        w.push(format!(
            "[IY-O517] the motor still burns at apogee + recovery.delay (t = {:.2} s, thrust {:.1} N): the {first} deployment is delayed to burnout at {t:.2} s",
            d.nominal_time, d.thrust
        ));
    }
    w.extend(deploy_warning(first, s.drogue_deploy_speed, s.drogue_deploy_q, "recovery.delay"));
    if dual {
        w.extend(deploy_warning("main", s.main_deploy_speed, s.main_deploy_q, "recovery.main_altitude"));
    }
    if !s.landed() {
        return w;
    }
    if s.drogue_deploy_time.is_none() {
        w.push(format!(
            "[IY-O519] parachute descent landed at {:.0} m/s: the parachute did not deploy before landing (recovery.delay = {} s)",
            s.landing_speed, cfg.recovery.delay
        ));
    } else if s.landing_speed > MAX_PARACHUTE_LANDING_SPEED {
        w.push(format!(
            "[IY-O520] parachute descent landed at {} m/s, which is above {MAX_PARACHUTE_LANDING_SPEED:.0} m/s: check recovery.cd_s",
            fmt_vs(s.landing_speed, MAX_PARACHUTE_LANDING_SPEED, 1)
        ));
    }
    w
}

/// Airspeed [m/s] and dynamic pressure \[Pa\] at a parachute deployment above which the canopy is unlikely to
/// survive the opening (a typical hobby canopy is built for deployment near apogee, at a few hundred Pa).
const MAX_DEPLOY_SPEED: f64 = 50.0;
const MAX_DEPLOY_Q: f64 = 2000.0;

/// Warning when the `what` canopy ("parachute", "drogue" or "main") opens faster than [`MAX_DEPLOY_SPEED`]
/// or at a dynamic pressure above [`MAX_DEPLOY_Q`]; `key` is the setting that decides when it opens.
fn deploy_warning(what: &str, speed: Option<f64>, q: Option<f64>, key: &str) -> Option<String> {
    let (v, q) = (speed?, q?);
    (v > MAX_DEPLOY_SPEED || q > MAX_DEPLOY_Q).then(|| {
        format!(
            "[IY-O518] the {what} opens at {} m/s (q = {} kPa): a canopy is unlikely to survive; the landing point assumes it does - check {key}",
            fmt_vs(v, MAX_DEPLOY_SPEED, 0),
            fmt_vs(q / 1000.0, MAX_DEPLOY_Q / 1000.0, 1)
        )
    })
}

/// Warning when a wind-profile run (`what` names the study: "wind grid" or "Monte Carlo sample")
/// scaled the profile by more than 3 or, for a nonzero wind, by less than 1/3: the largest
/// deviation among `summaries`, with the resulting winds aloft.
fn wind_scale_warning<'a>(cfg: &Config, what: &str, summaries: impl IntoIterator<Item = &'a Summary>) -> Option<String> {
    let extreme = |k: f64| (k.ln()).abs();
    let worst = summaries
        .into_iter()
        .filter_map(|s| s.wind_scale.map(|k| (k, s.wind_speed)))
        .filter(|&(k, v)| k.is_finite() && k > 0.0 && (k > 3.0 || (k < 1.0 / 3.0 && v > 0.0)))
        .max_by(|a, b| extreme(a.0).total_cmp(&extreme(b.0)))?;
    let (k, v) = worst;
    let aloft = wind_profile_extent(cfg).map_or(String::new(), |(_, _, vmax)| format!(": winds aloft up to {:.0} m/s", vmax * k));
    // The run with the largest deviation from the profile, up or down.
    let factor = if k >= 1.0 { fmt_vs(k, 3.0, 1) } else { fmt_vs(k, 1.0 / 3.0, 2) };
    Some(format!("[IY-O521] wind profile scaled by a factor of {factor} ({what} {v:.1} m/s vs profile mean {:.1} m/s){aloft}", v / k))
}

/// Warning when flights of a wind-profile dispersion study (`what`: "wind-grid cases" or "Monte
/// Carlo samples") reach above the top of the profile table. `flights` gives a key per flight
/// (the rows of one wind-grid wind or one Monte Carlo sample share the ascent) and its apogee (NaN
/// for a failed run).
fn profile_top_warning(cfg: &Config, what: &str, flights: impl IntoIterator<Item = ((u64, u64), f64)>) -> Option<String> {
    if cfg.wind.model != sim::WindModel::Profile {
        return None;
    }
    let (_, top, _) = wind_profile_extent(cfg)?;
    let mut apogee: std::collections::HashMap<(u64, u64), f64> = std::collections::HashMap::new();
    for (k, a) in flights {
        let e = apogee.entry(k).or_insert(f64::NAN);
        *e = e.max(a);
    }
    let above: Vec<f64> = apogee.values().copied().filter(|&a| a > top).collect();
    let highest = above.iter().copied().fold(f64::NAN, f64::max);
    (!above.is_empty()).then(|| {
        format!(
            "[IY-O522] {} of {} {what} reach above the top of the wind profile ({top:.0} m), up to {highest:.0} m: the wind above is held at the top value",
            above.len(),
            apogee.len()
        )
    })
}

/// (lowest altitude, top altitude, largest speed) of the wind profile table, when it can be read.
fn wind_profile_extent(cfg: &Config) -> Option<(f64, f64, f64)> {
    let path = cfg.resolve(cfg.wind.profile.as_deref()?);
    let text = std::fs::read_to_string(path).ok()?;
    let rows = sim::env::parse_wind_profile(strip_bom(&text)).ok()?;
    Some((rows.first()?.height, rows.last()?.height, rows.iter().map(|p| p.speed).fold(0.0, f64::max)))
}

/// `text` without a leading UTF-8 byte-order mark.
pub(crate) fn strip_bom(text: &str) -> &str {
    text.strip_prefix('\u{feff}').unwrap_or(text)
}

/// An error when the body length (metres, after the unit of the geometry file) is not that of a rocket.
fn check_length(cfg: &Config, length: f64) -> Result<()> {
    if !(LENGTH_RANGE.0..=LENGTH_RANGE.1).contains(&length) {
        anyhow::bail!(
            "[IY-O005] body length {length:.4} m is outside the plausible {}-{} m range: check the units of the geometry file and {}",
            LENGTH_RANGE.0,
            LENGTH_RANGE.1,
            unit_key(cfg)
        );
    }
    Ok(())
}

/// An error when the dry CG lies outside the body (`length` in metres, CG measured aft of the nose tip).
fn check_cg(cfg: &Config, length: f64) -> Result<()> {
    let cg = cfg.rocket.cg_dry;
    if cg > length {
        anyhow::bail!("[IY-O006] rocket.cg_dry = {cg} m is outside the body: it is measured aft of the nose tip and the body is {length:.4} m long (check {} and the unit of cg_dry)", unit_name(cfg));
    }
    Ok(())
}

/// An error when the motor does not lie inside the body: its aft end `motor.aft_x` (measured aft of
/// the nose tip, default the body length) must be at least the motor length and at most the body length.
fn check_motor_position(cfg: &Config, length: f64, motor_length: f64) -> Result<()> {
    const TOL: f64 = 1e-3;
    if motor_length > length + TOL {
        anyhow::bail!(
            "[IY-O007] the motor ({motor_length:.4} m) is longer than the body ({length:.4} m): check motor.eng (the motor length in its header, in millimetres) and {}",
            unit_name(cfg)
        );
    }
    let a = cfg.motor.aft_x.unwrap_or(length);
    if a - motor_length < -TOL || a > length + TOL {
        anyhow::bail!(
            "[IY-O008] {} puts the motor outside the body: the motor is {motor_length:.4} m long and the body {length:.4} m, so motor.aft_x (the motor's aft end, measured aft of the nose tip) must be between {motor_length:.4} and {length:.4} m",
            if cfg.motor.aft_x.is_some() { format!("motor.aft_x = {a} m") } else { format!("motor.aft_x (default: the body length {length:.4} m)") }
        );
    }
    Ok(())
}

fn load_motor(cfg: &Config) -> Result<Motor> {
    let eng = cfg.resolve(&cfg.motor.eng);
    let text = std::fs::read_to_string(&eng).with_context(|| format!("[IY-O013] cannot read motor file {}", eng.display()))?;
    let mut motor = Motor::parse(&text).with_context(|| format!("cannot read motor file {}", eng.display()))?;
    if let Some(m) = cfg.motor.propellant_mass {
        motor.propellant_mass = m;
    }
    Ok(motor)
}

fn show_geometry(g: &Geometry, panel: bool) {
    if ui().plain() {
        print_geometry(g);
    } else if panel && ui().rich() {
        println!();
        ui().print_panel(&view::geometry_panel(g));
    }
}

fn out_path(cfg: &Config, name: &str) -> Result<PathBuf> {
    let dir = cfg.out_dir();
    outfile::lock_dir(&dir)?;
    let p = dir.join(name);
    ui().record(&p);
    Ok(p)
}

/// The rocket as triangles in metres: the STL scaled by `rocket.stl_scale`, or the CAD file of `rocket.cad` tessellated
/// by OpenCASCADE (in its own unit, cached below `<output.dir>/cad/`).
fn load_rocket_triangles(cfg: &Config) -> Result<Vec<geom::stl::Triangle>> {
    let file = cfg.resolve(cfg.rocket.geometry_file());
    if cfg.rocket.cad.is_some() {
        let roots = [cfg.base_dir.clone()];
        return Ok(cfd::cad_input::tessellate_cad(&cfg.cfd_options(), &roots, &file, cfg.rocket.cad_unit, &cfg.out_dir())?.triangles);
    }
    let s = cfg.rocket.stl_scale;
    Ok(geom::stl::read_stl(&file).with_context(|| format!("cannot read STL {}", file.display()))?.into_iter().map(|t| t.map(|v| v * s)).collect())
}

fn geometry(cfg: &Config) -> Result<Geometry> {
    let stl = cfg.resolve(cfg.rocket.geometry_file());
    let tris = load_rocket_triangles(cfg)?;
    let opt = ExtractOptions { n_slices: cfg.aero.n_slices, nose_direction: cfg.nose_direction()?, fin_threshold: cfg.aero.fin_threshold };
    let mut g = geom::extract(&tris, &opt).with_context(|| format!("geometry extraction failed for {}", stl.display()))?;
    if let Some(o) = &cfg.rocket.fin_override {
        let r_body = g.ref_radius;
        let f = g.fins.get_or_insert(geom::FinSet {
            count: 0,
            root_chord: 0.0,
            tip_chord: 0.0,
            span: 0.0,
            sweep: 0.0,
            thickness: 0.0,
            te_thickness: None,
            x_le_root: 0.0,
            body_radius: r_body,
            cant_deg: 0.0,
        });
        f.count = o.count.unwrap_or(f.count);
        f.root_chord = o.root_chord.unwrap_or(f.root_chord);
        f.tip_chord = o.tip_chord.unwrap_or(f.tip_chord);
        f.span = o.span.unwrap_or(f.span);
        f.sweep = o.sweep.unwrap_or(f.sweep);
        f.thickness = o.thickness.unwrap_or(f.thickness);
        // Unset keeps the extracted trailing-edge width (an override of the other fields leaves the trailing edge alone).
        f.te_thickness = o.te_thickness.or(f.te_thickness);
        f.x_le_root = o.x_le_root.unwrap_or(f.x_le_root);
        if f.count == 0 || f.span <= 0.0 {
            g.fins = None;
        }
    }
    // The configured cant is part of the geometry the aero tables are built for.
    if let Some(f) = g.fins.as_mut() {
        f.cant_deg = cfg.rocket.cant_deg();
    }
    if let Some(w) = g.fins.as_ref().and_then(|f| geom::fin_overhang_warning(f, g.length)) {
        g.warnings.push(w);
    }
    *GEOMETRY_WARNINGS.lock().unwrap() = Some(g.warnings.clone());
    check_length(cfg, g.length).and_then(|_| check_cg(cfg, g.length)).map_err(|e| with_geometry_warnings(e, &g.warnings))?;
    Ok(g)
}

/// `e` followed by the plausibility warnings of the geometry extraction, which often name the cause of a
/// failed check (an open or odd mesh) and would otherwise be lost with the error.
fn with_geometry_warnings(e: anyhow::Error, warnings: &[String]) -> anyhow::Error {
    if warnings.is_empty() {
        return e;
    }
    let list: String = warnings.iter().map(|w| format!("\n  geometry warning: {w}")).collect();
    anyhow::anyhow!("{e:#}{list}")
}

/// Writes geometry.json and profile.csv; returns their paths.
fn write_geometry(cfg: &Config, g: &Geometry) -> Result<Vec<PathBuf>> {
    // Body axes in STL coordinates, so inertia products, CG offsets and the thrust offset can be given in body axes.
    let mut json = serde_json::to_value(g)?;
    let [bx, by, bz] = g.frame.body_basis();
    if let Some(o) = json.as_object_mut() {
        for (k, v) in [("body_x", bx), ("body_y", by), ("body_z", bz)] {
            o.insert(k.into(), serde_json::json!([v.x, v.y, v.z]));
        }
    }
    let (json_path, csv_path) = (out_path(cfg, "geometry.json")?, out_path(cfg, "profile.csv")?);
    outfile::write(&json_path, serde_json::to_string_pretty(&json)?)?;
    outfile::write_with(&csv_path, |f| {
        writeln!(f, "x,r,fin_span")?;
        for p in &g.profile {
            writeln!(f, "{:.6},{:.6},{:.6}", p.x, p.r, p.fin_span)?;
        }
        Ok(())
    })?;
    Ok(vec![json_path, csv_path])
}

fn print_geometry(g: &Geometry) {
    println!("Geometry");
    println!("  length          {:.4} m", g.length);
    println!("  diameter        {:.4} m (ref area {:.6} m^2)", 2.0 * g.ref_radius, g.ref_area);
    println!("  nose            length {:.4} m, joint angle {:.2} deg, volume ratio {:.3}", g.nose.length, g.nose.joint_half_angle_deg, g.nose.volume_ratio);
    if let Some(b) = &g.boattail {
        println!("  boattail        length {:.4} m, r {:.4} -> {:.4} m", b.length, b.r_fore, b.r_aft);
    }
    match &g.fins {
        Some(f) => {
            // The trailing-edge width is named only where it differs from the thickness (a wedge or a lens, not a plate).
            let te = if (f.trailing_edge_thickness() - f.thickness).abs() > 5e-5 { format!(" t_te {:.4}", f.trailing_edge_thickness()) } else { String::new() };
            println!(
                "  fins            {} x root {:.4} tip {:.4} span {:.4} sweep {:.4} t {:.4}{te} at x {:.4} m",
                f.count, f.root_chord, f.tip_chord, f.span, f.sweep, f.thickness, f.x_le_root
            )
        }
        None => println!("  fins            none detected"),
    }
}

fn fnv1a(h: &mut u64, bytes: &[u8]) {
    for b in bytes {
        *h ^= *b as u64;
        *h = h.wrapping_mul(0x100_0000_01b3);
    }
}

/// Mach step of the aero table: `aero.general_mach_step` for a general Barrowman table, `aero.mach_step` otherwise.
fn mach_step(cfg: &Config) -> f64 {
    if cfg.aero.table_kind == aero::table::TableKind::General && cfg.aero.method == config::AeroMethod::Barrowman {
        cfg.aero.general_mach_step
    } else {
        cfg.aero.mach_step
    }
}

fn aero_options(cfg: &Config) -> Result<AeroOptions> {
    let a = &cfg.aero;
    Ok(AeroOptions {
        mach_min: a.mach_min,
        mach_max: a.mach_max,
        mach_step: mach_step(cfg),
        alpha_max_deg: a.alpha_max_deg,
        alpha_step_deg: a.alpha_step_deg,
        reference_altitude: cfg.launch.altitude,
        atmosphere: cfg.atmosphere.build()?,
        roughness: cfg.rocket.roughness,
        fin_le_rounded: cfg.rocket.fin_le == "rounded",
        fin_te_square: cfg.rocket.fin_te == "square",
        extra_cd: cfg.rocket.extra_cd,
        nozzle_exit_area: std::f64::consts::PI * (cfg.motor.nozzle_exit_diameter / 2.0).powi(2),
        fin_body_carryover: fin_body_carryover(cfg),
    })
}

/// The fin-to-body carry-over in effect: `aero.fin_body_carryover` with the component build-up method, "none" with
/// the others. The panel method and CFD solve the interference themselves, and the parts they take from the component
/// build-up model (the large-angle continuation, the damping distribution, the roll and lag terms, which an external
/// table takes as well) stay those of the default model, so the key does not change their tables.
fn fin_body_carryover(cfg: &Config) -> aero::FinBodyCarryover {
    if cfg.aero.method == config::AeroMethod::Barrowman {
        cfg.aero.fin_body_carryover
    } else {
        aero::FinBodyCarryover::None
    }
}

/// Version of the aerodynamic model and of the table layout. Bump it whenever a change of the code
/// alters the coefficients computed from the same inputs, so that older cached tables are rebuilt.
const MODEL_VERSION: u32 = 17;

/// The part of the aero settings that determines the table: unused method blocks and the
/// resource/path-only CFD fields do not change the coefficients and are left out.
fn aero_inputs(cfg: &Config) -> Result<serde_json::Value> {
    let mut v = serde_json::to_value(&cfg.aero)?;
    if let Some(o) = v.as_object_mut() {
        o.remove("table");
        o.remove("calibration");
        // Without effect on the tables of the other methods (see `fin_body_carryover`): their cache keys do not move with it.
        if cfg.aero.method != config::AeroMethod::Barrowman {
            o.remove("fin_body_carryover");
        }
        if cfg.aero.method != config::AeroMethod::Panel {
            o.remove("panel");
        }
        if cfg.aero.method != config::AeroMethod::Cfd {
            o.remove("cfd");
        } else if let Some(c) = o.get_mut("cfd").and_then(|c| c.as_object_mut()) {
            for k in ["prefix", "su2", "mpi", "ranks_per_case", "parallel_cases", "timeout_minutes", "workdir"] {
                c.remove(k);
            }
            // RANS runs of several Mach numbers mesh each Mach number alone: only their tables differ from older ones.
            if let Some(layout) = cfd::mesh::table_stamp(&cfg.aero.cfd) {
                c.insert("rans_mesh_layout".into(), layout.into());
            }
            // The limiter of the RANS second-order stage enters as the stamp of a limiter other than the Van Albada edge limiter of
            // the first RANS cache keys (the key itself is not hashed): the limiter in effect decides, so an unset key and a
            // spelled-out default are the same table, and so are Euler tables whatever the key says.
            c.remove("limiter");
            if let Some(limiter) = cfg.aero.cfd.table_limiter_stamp() {
                c.insert("rans_limiter".into(), limiter.into());
            }
            // The non-dimensional formulation of a RANS table is a field of its own, written when the formulation in effect is
            // non-dimensional (the key unset, with Roe or HLLC, or `true`); SI units add nothing. The key itself is not hashed.
            c.remove("nondimensional");
            if cfg.aero.cfd.is_nondimensional() {
                c.insert("rans_nondimensional".into(), true.into());
            }
            // The fin-tip edge refinement of the RANS meshes of the CAD B-rep: a field when it is on (unset or `true`); `false`,
            // Euler and the other surfaces add nothing and keep their keys.
            c.remove("tip_refinement");
            if cfg.aero.cfd.refines_tip_edges() {
                c.insert("rans_tip_refinement".into(), true.into());
            }
            // The near-wake box of the RANS meshes: a field when it is on (`true` with RANS); `false` (the default) adds nothing.
            c.remove("wake_refinement");
            if cfg.aero.cfd.refines_wake() {
                c.insert("rans_wake_refinement".into(), true.into());
            }
        }
    }
    Ok(v)
}

/// The configuration builds its aerodynamic table with CFD and takes the base drag from the CFD base force (`rans_base =
/// "cfd"`), and reads no external table: the label of a table that has no record of its base ([`aero_quality::base_finding`]).
fn configured_cfd_base(cfg: &Config) -> bool {
    cfg.aero.table.is_none() && cfg.aero.method == config::AeroMethod::Cfd && cfg.aero.cfd.base_from_cfd()
}

fn source_hash(cfg: &Config) -> Result<String> {
    source_hash_of(cfg, false)
}

/// The cache key without `aero.cfd.size_factor`: equal for the levels of a grid study, which differ in nothing else
/// (`cfd-gci` compares it). Stored in `cfd_report.json`.
fn family_hash(cfg: &Config) -> Result<String> {
    source_hash_of(cfg, true)
}

/// The bytes of the extracted geometry that enter the cache key: its JSON with the numbers rounded to
/// [`cfd::case::HASH_DIGITS`] significant digits. The geometry comes out of floating-point sums and trigonometry whose last
/// digit depends on the machine (the maths library, the instruction set).
fn geometry_key_bytes<T: Serialize>(geometry: &T) -> Result<Vec<u8>> {
    let mut v = serde_json::to_value(geometry)?;
    cfd::case::round_floats(&mut v, cfd::case::HASH_DIGITS);
    Ok(serde_json::to_vec(&v)?)
}

fn source_hash_of(cfg: &Config, without_size_factor: bool) -> Result<String> {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    let stl = cfg.resolve(cfg.rocket.geometry_file());
    let bytes = if cfg.rocket.cad.is_some() {
        std::fs::read(&stl).with_context(|| format!("[IY-G016] cannot read the CAD file {}", stl.display()))?
    } else {
        std::fs::read(&stl).with_context(|| format!("[IY-G001] cannot read STL {}", stl.display()))?
    };
    fnv1a(&mut h, &bytes);
    // The extracted geometry (after scale, nose direction, fin override and cant) enters as well, so a change
    // of the extraction code invalidates cached tables without a MODEL_VERSION bump. Its numbers are rounded first
    // ([`geometry_key_bytes`]): the last digits of a float differ between machines, and a table built on one must be
    // reusable on another.
    fnv1a(&mut h, &geometry_key_bytes(&geometry(cfg)?)?);
    if cfg.aero.method == config::AeroMethod::Cfd && cfg.aero.cfd.surface == cfd::SurfaceKind::Step {
        // The CAD file is the CFD wall.
        let f = cfg.cfd_options().step_file;
        fnv1a(&mut h, &std::fs::read(&f).with_context(|| format!("[IY-O014] cannot read the CAD file {}", f.display()))?);
    }
    #[derive(Serialize)]
    struct Inputs<'a> {
        scale: f64,
        #[serde(skip_serializing_if = "Option::is_none")]
        cad_unit: Option<cfd::StepUnit>,
        nose: &'a str,
        fins: &'a Option<config::FinOverride>,
        cant_deg: f64,
        aero: serde_json::Value,
        atmosphere: &'a sim::AtmosphereConfig,
        opt: AeroOptions,
        version: &'a str,
        model_version: u32,
    }
    let mut aero = aero_inputs(cfg)?;
    if without_size_factor {
        if let Some(c) = aero.get_mut("cfd").and_then(|c| c.as_object_mut()) {
            c.remove("size_factor");
        }
    }
    let inputs = Inputs {
        scale: cfg.rocket.stl_scale,
        cad_unit: cfg.rocket.cad.is_some().then_some(cfg.rocket.cad_unit),
        nose: &cfg.rocket.nose_direction,
        fins: &cfg.rocket.fin_override,
        cant_deg: cfg.rocket.cant_deg(),
        aero,
        atmosphere: &cfg.atmosphere,
        opt: aero_options(cfg)?,
        version: env!("CARGO_PKG_VERSION"),
        model_version: MODEL_VERSION,
    };
    fnv1a(&mut h, serde_json::to_string(&inputs)?.as_bytes());
    Ok(format!("{h:016x}"))
}

/// Which result file a run hash belongs to; each depends on the part of the configuration that produced it.
#[derive(Clone, Copy, PartialEq, Eq)]
enum RunKind {
    Flight,
    WindGrid,
    MonteCarlo,
}

/// Identifies the configuration (and the input files) a result was computed with: written into
/// summary.json, dispersion_meta.json and dispersion_summary.json, and compared when the KML is
/// assembled from files of earlier runs. Output location and resources do not enter.
fn run_hash(cfg: &Config, kind: RunKind) -> String {
    let mut v = serde_json::to_value(cfg).unwrap_or_default();
    if let Some(o) = v.as_object_mut() {
        o.remove("output");
        o.remove("resources");
        // The limiter key is replaced by the stamp of the limiter in effect below, as in the cache key of the table.
        // The same holds for the formulation of the RANS cases.
        if let Some(c) = o.get_mut("aero").and_then(|a| a.get_mut("cfd")).and_then(|c| c.as_object_mut()) {
            c.remove("limiter");
            c.remove("nondimensional");
            c.remove("tip_refinement");
            c.remove("wake_refinement");
        }
        match kind {
            RunKind::Flight => {
                o.remove("dispersion");
            }
            RunKind::WindGrid | RunKind::MonteCarlo => {
                if let Some(d) = o.get_mut("dispersion").and_then(|d| d.as_object_mut()) {
                    d.remove("mode");
                    let drop: &[&str] = if kind == RunKind::WindGrid { &["monte_carlo"] } else { &["wind_speeds", "directions"] };
                    for k in drop {
                        d.remove(*k);
                    }
                }
            }
        }
    }
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    fnv1a(&mut h, v.to_string().as_bytes());
    fnv1a(&mut h, env!("CARGO_PKG_VERSION").as_bytes());
    fnv1a(&mut h, &MODEL_VERSION.to_le_bytes());
    // The tables of RANS runs of several Mach numbers come from one mesh per Mach number (see `aero_inputs`).
    if let Some(layout) = cfd::mesh::table_stamp(&cfg.aero.cfd).filter(|_| cfg.aero.method == config::AeroMethod::Cfd) {
        fnv1a(&mut h, &layout.to_le_bytes());
    }
    if let Some(limiter) = cfg.aero.cfd.table_limiter_stamp().filter(|_| cfg.aero.method == config::AeroMethod::Cfd) {
        fnv1a(&mut h, limiter.as_bytes());
    }
    if cfg.aero.cfd.is_nondimensional() && cfg.aero.method == config::AeroMethod::Cfd {
        fnv1a(&mut h, b"rans_nondimensional");
    }
    if cfg.aero.cfd.refines_tip_edges() && cfg.aero.method == config::AeroMethod::Cfd {
        fnv1a(&mut h, b"rans_tip_refinement");
    }
    if cfg.aero.cfd.refines_wake() && cfg.aero.method == config::AeroMethod::Cfd {
        fnv1a(&mut h, b"rans_wake_refinement");
    }
    let mut files = vec![cfg.resolve(cfg.rocket.geometry_file()), cfg.resolve(&cfg.motor.eng)];
    if cfg.aero.method == config::AeroMethod::Cfd && cfg.aero.cfd.surface == cfd::SurfaceKind::Step {
        files.push(cfg.cfd_options().step_file);
    }
    files.extend(cfg.aero.calibration.as_deref().map(|p| cfg.resolve(p)));
    files.extend(cfg.wind.profile.as_deref().map(|p| cfg.resolve(p)));
    if kind == RunKind::MonteCarlo && cfg.dispersion.monte_carlo.aero_uncertainty == sim::AeroUncertaintyMode::Table {
        files.push(aero_uncertainty::path(cfg));
    }
    if let Some(t) = cfg.aero.table.as_deref().map(|p| cfg.resolve(p)) {
        // The JSON sidecar (reference area and diameter, length, extrapolation, ...) belongs to the table.
        files.push(t.with_extension("json"));
        files.push(t);
    }
    for f in files {
        // An unreadable file hashes as empty: the run itself reports the real error.
        fnv1a(&mut h, &std::fs::read(&f).unwrap_or_default());
    }
    format!("{h:016x}")
}

/// Warning for an external table without the lag and Magnus columns.
const NO_LAG_COLUMNS_FILLED: &str =
    "[IY-O525] the external aero table has no lag/Magnus columns: the apparent-mass (lag) sums were filled from the geometry (component build-up); Magnus force and induced roll are 0. If its damping sums hold a measured or CFD Cmq + Cmalphadot (which already contains these terms), write lag_l0 and lag_l1 columns of 0 so they are not counted twice";
const NO_FIN_COUNT: &str = "[IY-O526] the aero table has an induced roll cl4 but no fin_count in its sidecar: the sin(4 phi) form of four fins is assumed";
const NO_LAG_COLUMNS_NO_GEOMETRY: &str =
    "[IY-O527] the external aero table has no lag/Magnus columns and the geometry is unavailable: the flight has no apparent-mass (lag) terms, Magnus force or induced roll";

/// External table (`aero.method = "table"`) in an older column set without the lag (apparent-mass),
/// induced-roll and Magnus columns: fills the lag sums from the component build-up model of the
/// STL geometry, as the roll terms. Returns the warning (none for a table with the columns or
/// another method).
fn fill_external_lag_terms(cfg: &Config, t: &mut AeroTable) -> Vec<String> {
    if cfg.aero.method != config::AeroMethod::Table {
        return Vec::new();
    }
    let mut w = Vec::new();
    if t.has_induced_roll() && t.meta.fin_count.is_none() {
        w.push(NO_FIN_COUNT.to_string());
    }
    if t.has_lag_columns() {
        return w;
    }
    w.push(match geometry(cfg).and_then(|g| fill_lag_terms(cfg, &g, t)) {
        Ok(()) => NO_LAG_COLUMNS_FILLED.to_string(),
        Err(_) => NO_LAG_COLUMNS_NO_GEOMETRY.to_string(),
    });
    w
}

/// Fills the lag (apparent-mass) sums of a table from the component build-up model of the geometry
/// `g` (body volume and fin wing-body sections), as the roll terms, and records the fin count (the
/// induced roll `cl4` applies to four fins). Panel and CFD tables and external tables without the
/// lag columns get them this way.
fn fill_lag_terms(cfg: &Config, g: &Geometry, table: &mut AeroTable) -> Result<()> {
    let model = AeroModel::new(g.clone(), aero_options(cfg)?);
    table.set_lag_terms(|m| model.lag_sums(m));
    if table.meta.fin_count.is_none() {
        table.meta.fin_count = Some(g.fins.as_ref().map_or(0, |f| f.count));
    }
    Ok(())
}

/// Monte Carlo sigmas that act on table columns the table does not have: `magnus_scale` without
/// any Magnus slope (no built-in method estimates `cnpa`, `cmpa`).
fn aero_sigma_warnings(cfg: &Config, t: &AeroTable) -> Vec<String> {
    let mc = &cfg.dispersion.monte_carlo;
    let mut w = Vec::new();
    if mc.magnus_scale > 0.0 && !t.has_magnus_terms() {
        w.push(format!(
            "[IY-O523] dispersion.monte_carlo.magnus_scale = {} has no effect: the aero table has no Magnus slopes (cnpa = cmpa = 0; no built-in method estimates them, supply them in an external table)",
            mc.magnus_scale
        ));
    }
    if mc.lag_scale > 0.0 && !t.has_lag_terms() {
        w.push(format!("[IY-O524] dispersion.monte_carlo.lag_scale = {} has no effect: the aero table has no lag sums (lag_l0 = lag_l1 = 0)", mc.lag_scale));
    }
    w
}

/// Load the cached table when its inputs are unchanged, otherwise rebuild and save it.
fn aero_table(cfg: &Config, force: bool) -> Result<AeroTable> {
    aero_table_for(cfg, force, Sub::Sim)
}

const BAR_T: &str = "  {spinner:.cyan} {prefix:<12.bold} {bar} {pos}/{len} {percent:>3}%  {elapsed:.dim}  ETA {eta_safe:.yellow}\n      {msg:.dim}";

/// Axis grids of the general tables expanded from axisymmetric ones.
fn general_axes() -> (Vec<f64>, Vec<f64>) {
    (aero::table::angle_axis(180.0, 30.0, 2.0, 10.0), aero::table::angle_axis(90.0, 30.0, 2.0, 10.0))
}

fn aero_table_for(cfg: &Config, force: bool, sub: Sub) -> Result<AeroTable> {
    let mut t = aero_table_inner(cfg, force, sub)?;
    if cfg.aero.method == config::AeroMethod::Table && !t.has_roll_terms() {
        // External table without roll data: use the Barrowman roll terms of the current geometry.
        match geometry(cfg) {
            Ok(g) => {
                let model = AeroModel::new(g, aero_options(cfg)?);
                if model.roll_terms(0.5) != (0.0, 0.0) {
                    t.set_roll_terms(|m| model.roll_terms(m));
                    eprintln!("note: the external aero table has no roll terms; cant forcing and roll damping were filled from Barrowman for the current fins");
                }
            }
            Err(e) => eprintln!(
                "{}",
                ui::warning_line(&format!(
                    "[IY-O528] the external aero table has no roll terms and the geometry is unavailable ({e:#}); the rocket will not roll"
                ))
            ),
        }
    }
    print_warnings(&fill_external_lag_terms(cfg, &mut t));
    if cfg.aero.table_kind == aero::table::TableKind::General && t.kind() == aero::table::TableKind::Axisymmetric {
        let start = std::time::Instant::now();
        let u = ui();
        let (alphas, betas) = general_axes();
        t = t.to_general(alphas, betas);
        let (nm, na, nb) = (t.meta.machs.len(), t.meta.alphas_deg.len(), t.meta.betas_deg.len());
        if cfg.aero.method != config::AeroMethod::Table {
            let path = out_path(cfg, "aero_table.csv")?;
            t.save(&path)?;
            if u.plain() {
                println!("General table: {nm} Mach x {na} alpha x {nb} beta = {} rows in {:.2?} -> {}", t.rows(), start.elapsed(), path.display());
            }
        }
        u.done_line("General table", &format!("{nm} Mach x {na} alpha x {nb} beta ({} rows)", t.rows()), start.elapsed());
    }
    // Lookups made while building the table (panel, CFD, the drag file) are not flight lookups.
    t.reset_out_of_range_stats();
    if sub == Sub::Aero {
        if let Some(path) = &cfg.aero.calibration {
            println!("calibration: {} (not applied to the table file)", path.display());
        }
    } else {
        calibration::apply(cfg, &mut t)?;
    }
    Ok(t)
}

fn aero_table_inner(cfg: &Config, force: bool, sub: Sub) -> Result<AeroTable> {
    let u = ui();
    let t_start = std::time::Instant::now();
    match cfg.aero.method {
        config::AeroMethod::Barrowman | config::AeroMethod::Panel | config::AeroMethod::Cfd => {}
        config::AeroMethod::Table => {
            if cfg.aero_table_source.is_some() {
                anyhow::bail!("[IY-O002] --aero-table cannot be used with aero.method = \"table\": the table is aero.table");
            }
            let path = cfg.resolve(cfg.aero.table.as_deref().context("[IY-O012] aero.table is required when aero.method = \"table\"")?);
            let t = AeroTable::load(&path).with_context(|| format!("cannot load aero table {}", path.display()))?;
            if u.plain() {
                println!("Using external aero table {} ({} rows)", path.display(), t.rows());
            }
            u.done_line("Aero table", &format!("external {} ({} rows)", ui::short_path(&path), t.rows()), t_start.elapsed());
            show_table(&t, None, sub);
            return Ok(t);
        }
    }
    let path = out_path(cfg, "aero_table.csv")?;
    let hash = source_hash(cfg)?;
    if let Some(src) = &cfg.aero_table_source {
        if force {
            anyhow::bail!("[IY-O003] --aero-table and --force cannot be used together");
        }
        let t = adopt_aero_table(src, &path, &hash)?;
        if u.plain() {
            println!("Using aero table {} ({} rows, cache key {hash}) -> {}", src.display(), t.rows(), path.display());
        }
        u.done_line("Aero table", &format!("reused {} ({} rows)", ui::short_path(src), t.rows()), t_start.elapsed());
        show_table(&t, None, sub);
        return Ok(t);
    }
    if !force && path.exists() {
        if let Ok(t) = AeroTable::load(&path) {
            if t.meta.source_hash == hash {
                if u.plain() {
                    println!("Using cached aero table {} ({} rows)", path.display(), t.rows());
                }
                u.done_line("Aero table", &format!("cached {} ({} rows)", ui::short_path(&path), t.rows()), t_start.elapsed());
                show_table(&t, None, sub);
                return Ok(t);
            }
        }
    }
    if cfg.aero.method == config::AeroMethod::Cfd {
        print_warnings(&cfg.aero.cfd.warnings());
        // Fail early (before the geometry step) when the tools are missing.
        let tools = cfd::check_tools(&cfg.aero.cfd)?;
        print_warnings(&tools.warnings());
    }
    let start = std::time::Instant::now();
    let step = u.step("Extracting geometry");
    let g = geometry(cfg)?;
    write_geometry(cfg, &g)?;
    step.done(&view::geometry_detail(&g));
    show_geometry(&g, sub == Sub::Aero);
    if sub == Sub::Aero {
        print_warnings(&g.warnings);
    }
    if cfg.aero.method == config::AeroMethod::Panel {
        return panel_table(cfg, g, hash, &path, start, sub);
    }
    if cfg.aero.method == config::AeroMethod::Cfd {
        return cfd_table(cfg, g, hash, &path, start, sub);
    }
    let model = AeroModel::new(g, aero_options(cfg)?);
    let n_rows = aero_grid_len(cfg);
    let pb = u.bar(n_rows as u64, "Barrowman", BAR_T);
    pb.set_message("Mach rows of the analytic table");
    let table = AeroTable::build_with_progress(&model, hash, cfg.aero.extrapolation, &|done, _| pb.set_position(done as u64));
    pb.finish_and_clear();
    let mut table = table;
    aero_quality::stamp(&mut table, "barrowman");
    aero_quality::stamp_fin_body_carryover(&mut table, fin_body_carryover(cfg));
    table.save(&path)?;
    remove_stale_cfd_drag(cfg);

    outfile::write_with(&out_path(cfg, "aero_drag.csv")?, |f| {
        writeln!(f, "mach,reynolds,friction,nose,base,fins,boattail,extra,cd_off,cd_on,cna,xcp")?;
        for &m in &table.meta.machs {
            let off = model.cd0(m, false);
            let on = model.cd0(m, true);
            let c = table.lookup(m, 0.0);
            writeln!(
                f,
                "{m},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e}",
                off.reynolds,
                off.friction,
                off.nose,
                off.base,
                off.fins,
                off.boattail,
                off.extra,
                off.total(),
                on.total(),
                c.cna,
                c.xcp
            )?;
        }
        Ok(())
    })?;
    let c = table.lookup(0.3, 0.0);
    if u.plain() {
        println!("Aero table: {} rows in {:.2?} -> {}", table.rows(), start.elapsed(), path.display());
        println!("  M=0.3: CNa {:.3} /rad, Xcp {:.4} m, CD0 {:.3}", c.cna, c.xcp, c.ca_off);
    }
    u.done_line("Aero table", &format!("Barrowman, {} rows", table.rows()), start.elapsed());
    show_table(&table, Some(start.elapsed()), sub);
    Ok(table)
}

/// Files of the aero step that are copied with a reused table (the ones that exist).
const AERO_SIDE_FILES: [&str; 8] =
    ["geometry.json", "profile.csv", "aero_drag.csv", "aero_drag_cfd.csv", "panel_cp.csv", "cfd_report.json", "cfd_cases.csv", aero::uncertainty::FILE_NAME];

/// Removes the `aero_drag_cfd.csv` of an earlier CFD table from an output directory that now gets a table of another method.
fn remove_stale_cfd_drag(cfg: &Config) {
    let _ = std::fs::remove_file(cfg.out_dir().join(CFD_DRAG_FILE));
}

/// The split of the axial force of a CFD table into the CFD part and the empirical increments.
const CFD_DRAG_FILE: &str = "aero_drag_cfd.csv";

/// `--aero-table SRC`: loads the table at SRC (a file or a directory with aero_table.csv), checks that
/// its cache key is `hash` and copies it with its sidecar and the aero side files to `dest`'s directory.
fn adopt_aero_table(src: &Path, dest: &Path, hash: &str) -> Result<AeroTable> {
    let src = if src.is_dir() { src.join("aero_table.csv") } else { src.to_path_buf() };
    let t = AeroTable::load(&src).with_context(|| format!("--aero-table: cannot load aero table {}", src.display()))?;
    if t.meta.source_hash != hash {
        anyhow::bail!(
            "[IY-O004] --aero-table: {} was built for another rocket or other aero settings (cache key {} vs {hash} of this configuration); \
             build it for this configuration with `ignisyeet aero` or leave out --aero-table",
            src.display(),
            t.meta.source_hash
        );
    }
    let same = |a: &Path, b: &Path| matches!((a.canonicalize(), b.canonicalize()), (Ok(x), Ok(y)) if x == y);
    if same(&src, dest) {
        return Ok(t);
    }
    let (sdir, ddir) = (src.parent().unwrap_or(Path::new(".")), dest.parent().unwrap_or(Path::new(".")));
    let mut files: Vec<(PathBuf, PathBuf)> = vec![(src.with_extension("json"), dest.with_extension("json"))];
    files.extend(AERO_SIDE_FILES.iter().map(|n| (sdir.join(n), ddir.join(n))).filter(|(a, _)| a.exists()));
    for (a, b) in &files {
        std::fs::copy(a, b).with_context(|| format!("[IY-O016] cannot copy {} to {}", a.display(), b.display()))?;
        ui().record(b);
    }
    // The CSV last: a run that stops halfway leaves no table without its sidecar.
    std::fs::copy(&src, dest).with_context(|| format!("[IY-O016] cannot copy {} to {}", src.display(), dest.display()))?;
    Ok(t)
}

fn aero_grid_len(cfg: &Config) -> usize {
    let a = &cfg.aero;
    ((a.mach_max - a.mach_min.max(0.0)) / mach_step(cfg)).round().max(1.0) as usize + 1
}

fn show_table(t: &AeroTable, elapsed: Option<std::time::Duration>, sub: Sub) {
    if sub == Sub::Aero && ui().rich() {
        println!();
        ui().print_panel(&view::table_panel(t, elapsed));
    }
}

/// The rocket surface in metres as the CFD reference (needed for `surface = "stl"` and `"step"`): the STL, or the
/// tessellation of the CAD file.
fn raw_stl(cfg: &Config) -> Result<Vec<geom::stl::Triangle>> {
    load_rocket_triangles(cfg)
}

/// Build the coefficient table with SU2.
fn cfd_table(cfg: &Config, g: Geometry, hash: String, path: &Path, start: std::time::Instant, sub: Sub) -> Result<AeroTable> {
    use cfd::CfdStage as St;
    use std::sync::atomic::{AtomicUsize, Ordering};
    let u = ui();
    let pb = u.bar(1, "CFD", BAR_T);
    let finished = AtomicUsize::new(0);
    let progress = |st: St| match st {
        St::Mesh => pb.set_message("surface and volume mesh"),
        St::Case { index, total, mach, alpha, iter, residual } => {
            pb.set_length(total as u64);
            let msg = if iter == 0 {
                format!("case {}/{total}: M={mach:.2} alpha={alpha:.1} deg, starting", index + 1)
            } else {
                format!("case {}/{total}: M={mach:.2} alpha={alpha:.1} deg, iter {iter}, log10 res {residual:.2}", index + 1)
            };
            pb.set_message(msg);
        }
        St::CaseDone { total, .. } => {
            pb.set_length(total as u64);
            pb.set_position(finished.fetch_add(1, Ordering::SeqCst) as u64 + 1);
        }
        St::Table => pb.set_message("filling the aero table"),
        St::Done => {}
    };
    let out_dir = cfg.out_dir();
    let opt = cfg.cfd_options();
    let raw = if opt.surface_is_user_shape() { Some(raw_stl(cfg)?) } else { None };
    let built =
        cfd::build_table_with_progress(&g, &opt, &aero_options(cfg)?, &out_dir, hash, cfg.aero.extrapolation, &cfd_budget(cfg), raw.as_deref(), &progress);
    pb.finish_and_clear();
    let (mut table, mut report) = match built {
        Ok(built) => built,
        Err(e) => {
            // The cases were solved but the table cannot be built (every case at an edge Mach number failed): the run leaves the
            // record of its cases all the same (`cfd_cases.csv` was written by the run), then ends with the error.
            if let Some(failure) = e.downcast_ref::<cfd::TableFailure>() {
                record_failed_table(cfg, failure, &out_dir)?;
            }
            return Err(e);
        }
    };
    report.family_hash = family_hash(cfg).ok();
    fill_lag_terms(cfg, &g, &mut table)?;
    aero_quality::stamp(&mut table, "cfd");
    table.save(path)?;
    outfile::write(&out_path(cfg, "cfd_report.json")?, serde_json::to_string_pretty(&report)?)?;
    write_cfd_drag(cfg, &report)?;
    ui().record(&out_dir.join("cfd_cases.csv"));
    if u.plain() {
        println!("{}", cfd_table_line(&report, start.elapsed(), path));
    }
    u.done_line(
        "CFD",
        &format!("{} cases, {} failed, {} unconverged, {} cells", report.cases, report.failed.len(), report.unconverged.len(), report.mesh_cells),
        start.elapsed(),
    );
    u.info_line("CFD convergence", &report.convergence.counts.line());
    print_warnings(&cfd::stalled_warning(&report.stalled_cases).into_iter().collect::<Vec<_>>());
    print_warnings(&cfd::convergence::not_converged_warning(&report.convergence).into_iter().collect::<Vec<_>>());
    // IY-F530: the count of the cases that ran past their stop decision (the first of its lines in the report)
    print_warnings(&report.warnings.iter().find(|w| w.starts_with("[IY-F530]")).cloned().into_iter().collect::<Vec<_>>());
    // RANS: the label of the base drag and the CFD base force against the model base; IY-F548 for the CFD base.
    if let Some(b) = &report.base_crosscheck {
        u.info_line("Base drag", &cfd::base_check::summary(b));
        print_warnings(&report.warnings.iter().filter(|w| w.starts_with("[IY-F548]")).cloned().collect::<Vec<_>>());
    }
    show_table(&table, Some(start.elapsed()), sub);
    Ok(table)
}

/// The summary line of a CFD table in plain output. The failed cases are those with no result; the unconverged ones are the cases
/// with a result whose status is not converged (`unconverged` of the report, [`cfd::unconverged_result`]). The status is the one
/// a case gives the nodes that depend on it ([`cfd::quality::case_status`]: for a RANS case the worse of the classification and
/// the RANS verdict, for an Euler case the classification), which `aero_quality` and exit status 3 of `sim` and `dispersion`
/// read. Both counts take every case of the run, the roll cases of `roll_damping` included, although no node of the table
/// depends on those (they set the roll damping only). The `CFD convergence` line that follows it counts the classification alone.
fn cfd_table_line(report: &cfd::CfdReport, elapsed: std::time::Duration, path: &Path) -> String {
    format!(
        "Aero table: CFD, {} cases ({} failed, {} unconverged), {} cells, {:.1?} -> {}",
        report.cases,
        report.failed.len(),
        report.unconverged.len(),
        report.mesh_cells,
        elapsed,
        path.display()
    )
}

/// The record of a CFD run whose table could not be built: `cfd_report.json` from the report the library returned in its error,
/// with the family hash (`cfd_cases.csv` was written by the run itself), and the convergence line and warnings the run would have
/// ended with.
fn record_failed_table(cfg: &Config, failure: &cfd::TableFailure, out_dir: &Path) -> Result<()> {
    let mut report = (*failure.report).clone();
    report.family_hash = family_hash(cfg).ok();
    outfile::write(&out_path(cfg, "cfd_report.json")?, serde_json::to_string_pretty(&report)?)?;
    ui().record(&out_dir.join("cfd_cases.csv"));
    ui().info_line("CFD convergence", &report.convergence.counts.line());
    print_warnings(&cfd::stalled_warning(&report.stalled_cases).into_iter().collect::<Vec<_>>());
    print_warnings(&cfd::convergence::not_converged_warning(&report.convergence).into_iter().collect::<Vec<_>>());
    print_warnings(&report.warnings.iter().find(|w| w.starts_with("[IY-F530]")).cloned().into_iter().collect::<Vec<_>>());
    Ok(())
}

/// Writes `aero_drag_cfd.csv`: for every row the CFD axial coefficient and each empirical increment that makes the table's
/// `ca_off` and `ca_on` (see `cfd::forces::AxialTerms`).
fn write_cfd_drag(cfg: &Config, report: &cfd::CfdReport) -> Result<()> {
    let path = out_path(cfg, CFD_DRAG_FILE)?;
    outfile::write_with(&path, |f| {
        writeln!(f, "{}", cfd::forces::AxialRow::CSV_HEADER)?;
        for r in &report.axial {
            writeln!(f, "{}", r.csv_line())?;
        }
        Ok(())
    })
}

/// `cfd-check --mesh`: the resolved parallelism and the memory estimate against the budget.
fn cfd_plan_line(plan: &cfd::RunPlan) -> String {
    let gb = |b: u64| b as f64 / 1e9;
    let budget = match &plan.memory {
        Some((b, source)) => format!("memory budget {:.1} GB ({source})", gb(*b)),
        None => "memory budget unknown (not checked)".to_string(),
    };
    format!(
        "Resources: {} ranks x {} concurrent cases, about {:.1} GB per case ({:.1} GB together), {budget}",
        plan.ranks,
        plan.parallel,
        gb(plan.bytes_per_case),
        gb(plan.bytes_per_case * plan.parallel as u64)
    )
}

/// Number of SU2 cases the run solves: the case list of the options after the run's own resolution (RANS solves the
/// -alpha cases instead of mirroring them). If the geometry cannot be built, the unresolved count is the fallback.
fn cfd_case_count(cfg: &Config, opt: &cfd::CfdOptions) -> usize {
    match geometry(cfg) {
        Ok(g) => cfd::case::case_list(&cfd::resolve_options(&g, opt)).len(),
        Err(_) => cfd::case::case_list(opt).len(),
    }
}

/// `cfd-check --mesh`: the refinement level and the cell count and size by distance from the wall (one line per band, with
/// the medians in millimetres).
fn cfd_size_bands_text(s: &cfd::mesh::MeshStats) -> String {
    let mut out = format!("  size_factor {}", s.size_factor);
    if s.size_bands.is_empty() {
        return out + "\n";
    }
    out += ", cell length (volume^(1/3)) by distance from the wall:\n";
    let mm = |v: Option<f64>| v.map_or("      -".to_string(), |v| format!("{:7.3}", v * 1e3));
    out += "    band            from [mm]   to [mm]      cells  median [mm]  p90 [mm]\n";
    for b in &s.size_bands {
        let to = b.to_m.map_or("   -".to_string(), |v| format!("{:7.2}", v * 1e3));
        out += &format!("    {:<14}{:9.2}  {:>8}  {:9}  {:>11}  {:>8}\n", b.name, b.from_m * 1e3, to, b.cells, mm(b.median_m), mm(b.p90_m));
    }
    out
}

/// `cfd-check`: report the CFD tools and their versions; with `mesh`, also build the volume mesh.
fn cfd_check(cfg: &Config, config_path: &Path, mesh: bool) -> Result<()> {
    let opt = &cfg.cfd_options();
    let roots = [cfg.base_dir.clone()];
    let r = cfd::tools::check_tools(opt, &roots);
    println!("CFD tools for {}", config_path.display());
    match &r.prefix {
        Some(p) => println!("  prefix      {}", p.display()),
        None => println!("  prefix      (none; using PATH)"),
    }
    for t in [&r.su2, &r.mpi, &r.gmsh, &r.manifold] {
        match (&t.problem, &t.version) {
            (None, v) => {
                println!("  {:<21}ok       {}  [{}]", t.name, v.as_deref().unwrap_or(""), t.path.as_ref().map(|p| p.display().to_string()).unwrap_or_default())
            }
            (Some(p), _) if t.name.starts_with("manifold3d") && opt.surface != cfd::SurfaceKind::Stl => {
                println!("  {:<21}not installed (only needed for surface = \"stl\")", t.name)
            }
            (Some(p), _) => println!("  {:<21}MISSING  {p}", t.name),
        }
    }
    for w in opt.warnings().into_iter().chain(r.warnings()) {
        println!("  {}", ui::warning_line(&w));
    }
    if r.ready(opt) {
        let n = cfd_case_count(cfg, opt);
        if opt.surface_is_user_shape() && matches!(opt.shape_symmetry, None | Some(cfd::config::ShapeSymmetry::Auto)) {
            // The mirror symmetry of an STL or STEP shape is only known after its check (`--mesh`); without it the count
            // is the full-domain upper bound.
            let what = if opt.surface == cfd::SurfaceKind::Step { "the STEP shape" } else { "the STL" };
            println!("CFD mode is ready (up to {n} cases for model {:?}; mirror symmetry of {what} reduces this, see --mesh).", opt.model);
        } else {
            println!("CFD mode is ready ({n} cases for model {:?}).", opt.model);
        }
    } else {
        let msg = cfd::not_installed_message(&r, opt);
        let first = msg.lines().next().unwrap_or("");
        match ui::split_code(first) {
            Some((code, rest)) => println!("error[{code}]: CFD mode is not available: {rest}"),
            None => println!("error: CFD mode is not available: {first}"),
        }
        anyhow::bail!("[IY-O009] CFD tools are missing");
    }
    if mesh {
        let g = geometry(cfg)?;
        let raw = if opt.surface_is_user_shape() { Some(raw_stl(cfg)?) } else { None };
        let t = std::time::Instant::now();
        let opt = cfg.cfd_options();
        let budget = cfd_budget(cfg);
        let m = cfd::mesh_only(&g, &opt, &aero_options(cfg)?, &cfg.out_dir(), &budget, raw.as_deref())?;
        let s = &m.stats;
        println!(
            "Mesh {} ({}): {} nodes, {} cells, {} wall triangles, {:.1?}",
            m.su2.display(),
            if m.cached { "cached" } else { "built" },
            s.nodes,
            s.cells,
            s.wall_triangles,
            t.elapsed()
        );
        if let Some(shown) = m.mach {
            for line in cfd::rans_mesh_notes(&cfd::rans_first_heights(&g, &opt, &aero_options(cfg)?), shown) {
                println!("{line}");
            }
        }
        println!("  cell types: {:?}", s.by_type);
        if s.bl_layers > 0 {
            println!(
                "  boundary layer: {} prism layers, first height {:.2e} m, thickness {:.2} mm, {} invalid prisms",
                s.bl_layers,
                s.bl_first_height,
                s.bl_thickness * 1e3,
                s.bl_invalid
            );
        }
        println!("  quality (SICN, 1 = ideal): min {:.3}, mean {:.3}, {} cells below 0.05", s.quality_sicn_min, s.quality_sicn_mean, s.cells_bad);
        if s.bl_layers > 0 {
            println!("  size jump at the layer top: 99 % within {:.1}, largest {:.1}", s.bl_top_ratio_p99, s.bl_top_ratio_max);
        }
        if let Some(q) = &s.quality_counts {
            println!("  tetrahedra below SICN 0.05 / 0.01: {} / {} of {}", q.sicn_below_0_05, q.sicn_below_0_01, q.tets);
            if q.bl_top_faces > 0 {
                println!(
                    "  layer top: {} faces, size jump 99.9 % within {:.1}, {} faces above 10, {} above 100",
                    q.bl_top_faces, q.bl_top_ratio_p99_9, q.bl_top_faces_above_10, q.bl_top_faces_above_100
                );
            }
        }
        if let Some(t) = &s.tip_refinement {
            println!("  {}", t.summary());
        }
        if let Some(w) = &s.wake_refinement {
            println!("  {}", w.summary());
        }
        for w in cfd::mesh::quality_warnings(s) {
            println!("  {}", ui::warning_line(&w));
        }
        print!("{}", cfd_size_bands_text(s));
        if let Some(info) = &m.stl {
            println!("STL geometry fidelity (base treatment: {}):", info.base_treatment);
            println!("{}", info.fidelity.summary());
        }
        if let Some(info) = &m.step {
            println!("CAD surface (surface = \"step\", base treatment: {}):", info.base_treatment);
            println!("{}", info.summary());
        }
        let plan = cfd::plan_resources_mesh(&opt, &budget, s.cells, s.nodes, cfd_case_count(cfg, &opt));
        println!("{}", cfd_plan_line(&plan));
        for n in &plan.notes {
            println!("  note: {n}");
        }
        if let Some(why) = plan.over_budget {
            anyhow::bail!("{}", cfd::scoped("aero.cfd:", &why));
        }
    }
    Ok(())
}

/// Build the coefficient table with the panel method and write its diagnostics.
fn panel_table(cfg: &Config, g: Geometry, hash: String, path: &Path, start: std::time::Instant, sub: Sub) -> Result<AeroTable> {
    use panel::PanelStage as St;
    let u = ui();
    let pb = u.bar(1, "Panel method", BAR_T);
    let stage_t = std::sync::Mutex::new(std::time::Instant::now());
    let progress = |st: St| match st {
        St::Mesh { subsonic_solves } => {
            pb.set_length(subsonic_solves as u64 + 3);
            pb.set_message("meshing body, fins and wake");
        }
        St::MeshReady { panels, wake_panels } => {
            pb.inc(1);
            pb.set_message(format!("mesh ready: {panels} panels + {wake_panels} wake panels"));
        }
        St::Subsonic { index, total, mach } => {
            *stage_t.lock().unwrap() = std::time::Instant::now();
            pb.set_message(format!("subsonic M={mach:.2} ({}/{total}): assembling, LU factorisation, solving", index + 1));
        }
        St::SubsonicDone { index, total, mach } => {
            pb.inc(1);
            pb.set_message(format!("subsonic M={mach:.2} ({}/{total}) solved in {}", index + 1, ui::fmt_dur(stage_t.lock().unwrap().elapsed())));
        }
        St::Supersonic => pb.set_message("supersonic local-inclination table"),
        St::SupersonicDone => pb.inc(1),
        St::Transonic => pb.set_message("transonic blend"),
        St::Columns { done, total } => pb.set_message(format!("filling Mach x alpha table {done}/{total}")),
        St::Done => pb.inc(1),
    };
    let built = panel::build_table_with_progress(&g, &cfg.aero.panel, &aero_options(cfg)?, hash, cfg.aero.extrapolation, &progress);
    pb.finish_and_clear();
    let (mut table, report) = built?;
    fill_lag_terms(cfg, &g, &mut table)?;
    aero_quality::stamp(&mut table, "panel");
    table.save(path)?;
    remove_stale_cfd_drag(cfg);
    outfile::write_via_path(&out_path(cfg, "panel_cp.csv")?, |tmp| panel::write_surface_cp(tmp, &report))?;
    outfile::write_with(&out_path(cfg, "aero_drag.csv")?, |f| {
        writeln!(f, "mach,cd_off,cd_on,cna,xcp")?;
        for &m in &table.meta.machs {
            let c = table.lookup(m, 0.0);
            writeln!(f, "{m},{:.6e},{:.6e},{:.6e},{:.6e}", c.ca_off, c.ca_on, c.cna, c.xcp)?;
        }
        Ok(())
    })?;
    let c = table.lookup(0.3, 0.0);
    if u.plain() {
        println!("Panel method: {} panels + {} wake panels, subsonic solves {:.2} s", report.panels, report.wake_panels, report.solve_seconds);
        for s in &report.subsonic {
            println!("  M={:.2}: CNa {:.3} /rad, Xcp {:.4} m", s.mach, s.cna, s.xcp);
        }
        println!("Aero table: {} rows in {:.2?} -> {}", table.rows(), start.elapsed(), path.display());
        println!("  M=0.3: CNa {:.3} /rad, Xcp {:.4} m, CD0 {:.3}", c.cna, c.xcp, c.ca_off);
    }
    u.done_line("Panel method", &format!("{} panels, {} subsonic solves", report.panels, report.subsonic.len()), start.elapsed());
    if sub == Sub::Aero && u.rich() {
        println!();
        u.print_panel(&view::panel_report_panel(&report));
    }
    show_table(&table, Some(start.elapsed()), sub);
    Ok(table)
}

/// The warning when the quality map of the table's sidecar was not usable and was ignored.
fn quality_map_warning(t: &AeroTable) -> Option<String> {
    t.quality_problem().map(|p| format!("[IY-A502] {p}; the table is used without it (its quality is unknown)"))
}

struct Prepared {
    table: AeroTable,
    motor: Motor,
    motor_aft_x: f64,
    geometry_warnings: Vec<String>,
    /// The research disturbances of `[research]` (None: none or `enabled = false`).
    research: Option<sim::Research>,
}

fn prepare(cfg: &Config) -> Result<Prepared> {
    let table = aero_table(cfg, false)?;
    check_cg(cfg, table.meta.length).map_err(|e| with_geometry_warnings(e, &geometry_warnings(cfg)))?;
    let motor = load_motor(cfg)?;
    check_motor_position(cfg, table.meta.length, motor.length)?;
    let motor_aft_x = cfg.motor.aft_x.unwrap_or(table.meta.length);
    let mut geometry_warnings = geometry_warnings(cfg);
    geometry_warnings.extend(motor.warnings());
    if cfg.aero.method == config::AeroMethod::Table {
        geometry_warnings.extend(table.sanity_warnings());
    }
    geometry_warnings.extend(quality_map_warning(&table));
    let research = match &cfg.research {
        Some(r) => r.build(motor.burn_time())?,
        None => None,
    };
    Ok(Prepared { table, motor, motor_aft_x, geometry_warnings, research })
}

fn simulation<'a>(cfg: &Config, p: &'a Prepared) -> Result<Simulation<'a>> {
    let r = &cfg.rocket;
    Ok(Simulation {
        table: &p.table,
        mass: r.mass_properties(),
        motor: &p.motor,
        motor_aft_x: p.motor_aft_x,
        launch: cfg.launch.clone(),
        recovery: cfg.recovery.clone(),
        wind: sim::Wind::from_config(&cfg.wind_config()).with_context(|| match &cfg.wind.profile {
            Some(p) => format!("cannot load wind profile {}", cfg.resolve(p).display()),
            None => "invalid wind configuration".to_string(),
        })?,
        atmosphere: cfg.atmosphere.build()?,
        earth: sim::Earth::from_config(&cfg.earth)?,
        settings: sim::Settings {
            dt: cfg.sim.dt,
            max_time: cfg.sim.max_time,
            output_interval: cfg.sim.output_interval,
            integrator: cfg.sim.integrator,
            attitude: cfg.sim.attitude,
            rtol: cfg.sim.rtol,
            atol: cfg.sim.atol,
        },
        aero_scale: if cfg.sim.quasi_steady { sim::AeroScale::quasi_steady() } else { sim::AeroScale::default() },
        thrust_line: cfg.motor.thrust_line(),
        fin_cant_deg: r.cant_deg(),
        aero_unc: None,
        research: p.research.as_ref(),
    })
}

/// An error for `--descent parachute` when the recovery is disabled.
fn check_descent_override(cfg: &Config, descent: Option<Descent>) -> Result<()> {
    if descent == Some(Descent::Parachute) && !cfg.recovery.enabled {
        anyhow::bail!("[IY-O001] --descent parachute needs recovery.enabled = true");
    }
    Ok(())
}

fn default_descent(cfg: &Config) -> Descent {
    cfg.sim.descent.unwrap_or(if cfg.recovery.enabled { Descent::Parachute } else { Descent::Ballistic })
}

/// Rough terminal speed [m/s] of a rocket of `mass` \[kg\] under a canopy of drag area `cd_s` [m^2] (sea-level
/// density 1.225 kg/m^3 as the progress estimate and the plain summary use).
pub(crate) fn chute_speed(mass: f64, cd_s: f64) -> f64 {
    (2.0 * mass * 9.80665 / (1.225 * cd_s.max(1e-3))).sqrt()
}

const SIM_T: &str = "  {spinner:.cyan} {prefix:<12.bold} {bar} {percent:>3}%  T+{simt:.cyan}  {elapsed:.dim}  ETA {eta_safe:.yellow}\n      {msg}";

/// Flies the configured rocket once, with a live progress bar when a terminal is attached.
fn fly(cfg: &Config, sim: &Simulation, descent: Descent) -> Result<sim::SimResult> {
    let u = ui();
    if !u.progress_on() {
        return sim.run(descent, true);
    }
    use console::style;
    use sim::flight::{Phase, Sample};
    const G: f64 = 9.80665;
    let alt0 = cfg.launch.altitude;
    let mass = cfg.rocket.dry_mass + sim.motor.propellant_mass;
    // Ideal burnout speed (reduced for drag) before the real one is known.
    let dv_est = (sim.motor.total_impulse() / (mass - 0.5 * sim.motor.propellant_mass).max(1e-3) - G * sim.motor.burn_time()).max(50.0);
    let v_chute = chute_speed(mass, cfg.recovery.main_cd_s.unwrap_or(cfg.recovery.cd_s));
    let max_time = cfg.sim.max_time;
    let descent_time = move |h: f64| match descent {
        Descent::Parachute => h / v_chute + cfg.recovery.delay,
        Descent::Ballistic => 1.5 * (2.0 * h / G).sqrt(),
    };
    let pb = u.bar_with(1000, "Flight", SIM_T, |st| {
        st.with_key("simt", |s: &indicatif::ProgressState, w: &mut dyn std::fmt::Write| {
            let _ = write!(w, "{:5.1}s/{:<5}", s.pos() as f64 / 100.0, format!("~{:.0}s", s.len().unwrap_or(0) as f64 / 100.0));
        })
    });
    let mut past_apogee = false;
    let mut obs = |smp: &Sample| {
        let h = (smp.alt - alt0).max(0.0);
        if smp.t > 0.2 && smp.phase != Phase::Rail && smp.vel_u < 0.0 {
            past_apogee = true;
        }
        let remaining = if past_apogee {
            descent_time(h)
        } else {
            let vz = if smp.thrust > 0.0 || smp.phase == Phase::Rail { smp.vel_u.max(dv_est) * 0.7 } else { smp.vel_u.max(0.0) } * 0.7;
            vz / G + descent_time(h + vz * vz / (2.0 * G))
        };
        let total = (smp.t + remaining).clamp(smp.t + 0.5, max_time.max(smp.t + 0.5));
        pb.set_length((total * 100.0) as u64);
        pb.set_position((smp.t * 100.0) as u64);
        let st = match smp.phase {
            Phase::Rail => style("rail").yellow(),
            Phase::Free if smp.thrust > 0.0 => style("powered").red().bold(),
            Phase::Free if past_apogee => style("descent").magenta(),
            Phase::Free => style("coast").cyan(),
            Phase::Parachute => style("parachute").green().bold(),
        };
        let stab = if smp.phase == Phase::Parachute { String::new() } else { format!("   stab {:.1} cal", smp.stability_cal) };
        pb.set_message(format!("{}  alt {:>7.1} m   v {:>6.1} m/s   Mach {:.2}{stab}", ui::pad(&st.to_string(), 9), h, smp.airspeed, smp.mach));
    };
    let r = sim.run_with_observer(descent, true, &mut obs);
    pb.finish_and_clear();
    r
}

/// Flies once and writes trajectory.csv, summary.json and the KML. Returns why the results are
/// incomplete (the flight did not land), which makes the process exit with [`EXIT_INCOMPLETE`].
/// Removes the trajectory.csv and summary.json of an earlier run of the output directory, so that a failed run
/// leaves no results that look like its own (plot.py would draw them).
fn remove_stale_flight_outputs(cfg: &Config) {
    for name in ["trajectory.csv", "summary.json"] {
        let _ = std::fs::remove_file(cfg.out_dir().join(name));
    }
}

/// Writes summary.json as the failure marker `{"failed": true, "error": ...}` after a failed `sim` run: the
/// plots report the failure instead of drawing an earlier trajectory.
fn write_failure_marker(cfg: &Config, e: &anyhow::Error) {
    let dir = cfg.out_dir();
    let _ = std::fs::create_dir_all(&dir);
    let json = serde_json::json!({ "failed": true, "error": format!("{e:#}") });
    let _ = outfile::write(&dir.join("summary.json"), serde_json::to_string_pretty(&json).unwrap_or_default());
}

/// File name of the KML document in the output directory.
const KML_FILE: &str = "ignisyeet.kml";

/// Outputs of a failed `sim` run: the failure marker in summary.json, and ignisyeet.kml (when it exists)
/// rewritten without the flight layer, so that neither shows the previous run's flight.
fn sim_failed(cfg: &Config, e: &anyhow::Error) {
    write_failure_marker(cfg, e);
    if cfg.output.kml && cfg.out_dir().join(KML_FILE).is_file() {
        if let Err(k) = write_kml(cfg, kml::Parts::default(), true) {
            // Do not leave the old flight behind when the file cannot be rewritten.
            let _ = std::fs::remove_file(cfg.out_dir().join(KML_FILE));
            if ui().mode != ui::Mode::Quiet {
                eprintln!("{}", ui::warning_line(&format!("[IY-O541] ignisyeet.kml removed: it could not be rewritten without the flight ({k:#})")));
            }
        } else if ui().mode != ui::Mode::Quiet {
            println!("  KML written without the flight layer: the simulation failed");
        }
    }
}

fn run_sim(cfg: &Config, descent: Option<Descent>) -> Result<Option<String>> {
    let u = ui();
    remove_stale_flight_outputs(cfg);
    let p = prepare(cfg)?;
    let descent = descent.unwrap_or_else(|| default_descent(cfg));
    if u.rich() {
        u.done_line(
            "Rocket model",
            &format!("L {:.3} m {d} D {:.4} m {d} {} aero rows", p.table.meta.length, p.table.meta.ref_diameter, p.table.rows(), d = u.g().dot),
            std::time::Duration::ZERO,
        );
    }
    let t0 = std::time::Instant::now();
    let simu = simulation(cfg, &p)?;
    let r = fly(cfg, &simu, descent)?;
    let general = p.table.kind() == aero::table::TableKind::General;
    u.done_line("Flight simulated", &format!("{descent:?}, {} samples, {} RHS evals", r.samples.len(), r.evals), t0.elapsed());
    let path = out_path(cfg, "trajectory.csv")?;
    write_trajectory(&path, &r.samples)?;
    let s = &r.summary;
    let landed = s.landed();
    let range = p.table.out_of_range_stats();
    let quality = p.table.quality_stats();
    let thrust_line = configured_thrust_line_check(cfg, &simu, s.apogee);
    let mut warnings = p.geometry_warnings.clone();
    warnings.extend(size_warnings(cfg, p.table.meta.length, p.table.meta.ref_diameter));
    warnings.extend(grid_warnings(cfg));
    warnings.extend(flight_warnings(cfg, s));
    warnings.extend(thrust_line_warning(thrust_line, &cfg.sim.thrust_line_check));
    warnings.extend(p.research.as_ref().map(research_warning));
    warnings.extend(range_warnings(&range, &p.table));
    warnings.extend(calibration::warnings(&p.table));
    let found = aero_quality::findings(&quality, &p.table);
    warnings.extend(found.warnings);
    warnings.extend(aero_quality::base_finding(&p.table, configured_cfd_base(cfg)));
    let angle = range_reason(&range, &p.table).or(found.not_usable);
    let mut json = summary_json(cfg, s, &warnings)?;
    calibration::record(cfg, &p.table, &mut json);
    json["aero_table_range"] = aero_range_json(&range);
    json["aero_quality"] = aero_quality::json(&quality, &p.table, &method_name(cfg));
    json["thrust_line_check"] = thrust_line_json(thrust_line, cfg.sim.thrust_line_check.tilt_deg);
    if p.research.is_some() {
        json["research"] = research_json(&r.research);
    }
    if simu.wind.model == sim::WindModel::Profile {
        json["wind_at_ref_height"] = ref_height_wind_json(&simu.wind);
    }
    let summary_path = out_path(cfg, "summary.json")?;
    outfile::write(&summary_path, serde_json::to_string_pretty(&json)?)?;
    if u.plain() {
        println!("Flight ({descent:?}, wind {:.1} m/s from {:.0} deg)", s.wind_speed, s.wind_direction_deg);
        println!("  rail exit       {:.2} s, {:.1} m/s, stability {:.2} cal", s.rail_exit_time, s.rail_exit_speed, s.stability_at_rail_exit);
        println!("  max speed       {:.1} m/s (Mach {:.2}), max q {:.1} kPa", s.max_speed, s.max_mach, s.max_dyn_pressure / 1000.0);
        println!("  min static margin {:.2} cal{} (free flight {})", static_margin_min(s), margin_location(s), free_flight_margin_text(s));
        if general {
            println!(
                "  pitch / yaw     {:.2} cal / {:.2} cal (general aero table: smallest margin in each plane)",
                s.static_margin_pitch_min_cal, s.static_margin_yaw_min_cal
            );
        }
        println!("  apogee          {:.1} m at {:.2} s", s.apogee, s.apogee_time);
        if let (Some(t), Some(v), Some(q)) = (s.drogue_deploy_time, s.drogue_deploy_speed, s.drogue_deploy_q) {
            println!("  deploy          {t:.2} s, {v:.1} m/s, q {:.2} kPa", q / 1000.0);
        }
        if let (Some(t), Some(h)) = (s.main_deploy_time, s.main_deploy_altitude) {
            let at = match (s.main_deploy_speed, s.main_deploy_q) {
                (Some(v), Some(q)) => format!(", {v:.1} m/s, q {:.2} kPa", q / 1000.0),
                _ => String::new(),
            };
            println!("  main deploy     {h:.1} m at {t:.2} s{at}");
        }
        if landed {
            println!(
                "  landing         {:.1} s, E {:.1} m, N {:.1} m ({:.6}, {:.6}), {:.1} m/s",
                s.landing_time, s.landing_east, s.landing_north, s.landing_lat, s.landing_lon, s.landing_speed
            );
        } else {
            println!("  landing         NONE: the rocket did not reach the ground within sim.max_time = {} s", cfg.sim.max_time);
        }
        println!("  -> {}", path.display());
        println!("  -> {}", summary_path.display());
    } else if u.rich() {
        println!();
        u.print_panel(&view::flight_panel(s, descent, true));
    }
    print_ref_height_wind(&simu.wind);
    print_warnings(&warnings);
    let unstable = stability_reason(s).or(angle);
    if landed {
        write_kml(cfg, kml::Parts { flight: Some(kml::Flight { samples: r.samples, summary: r.summary }), ..Default::default() }, false)?;
        Ok(unstable)
    } else {
        // The previous run's flight must not stay in the file: write it without the flight layer.
        if cfg.output.kml {
            write_kml(cfg, kml::Parts::default(), true)?;
            if u.mode != ui::Mode::Quiet {
                println!("  KML written without the flight layer: the flight has no landing point");
            }
        }
        Ok(unstable.or_else(|| Some(format!("[IY-O027] the flight did not land within sim.max_time = {} s", cfg.sim.max_time))))
    }
}

/// `aero.method` as written in the configuration.
fn method_name(cfg: &Config) -> String {
    format!("{:?}", cfg.aero.method).to_lowercase()
}

/// The free-flight minimum static margin for the plain summary; it has none when the airspeed never
/// exceeded 10 m/s before apogee.
fn free_flight_margin_text(s: &Summary) -> String {
    if s.min_stability_cal.is_finite() {
        format!("{:.2} cal", s.min_stability_cal)
    } else {
        "n/a (airspeed < 10 m/s)".to_string()
    }
}

/// A finite number as JSON, null otherwise.
fn finite_json(v: f64) -> serde_json::Value {
    if v.is_finite() {
        v.into()
    } else {
        serde_json::Value::Null
    }
}

/// The nominal wind of a dispersion study for dispersion_meta.json and dispersion_summary.json:
/// `wind_model`, the nominal `wind_speed` and `wind_direction_deg` (for a profile its mean speed and
/// the direction of its mean vector) and, for a profile, the nominal `wind_scale` (factor applied
/// to the CSV speeds; the wind grid and the Monte Carlo draws scale from there).
fn wind_json(w: &sim::Wind) -> serde_json::Map<String, serde_json::Value> {
    let mut m = serde_json::Map::new();
    m.insert("wind_model".into(), serde_json::to_value(w.model).unwrap_or_default());
    m.insert("wind_speed".into(), finite_json(w.speed));
    m.insert("wind_direction_deg".into(), finite_json(w.direction_deg));
    if w.model == sim::WindModel::Profile {
        m.insert("wind_scale".into(), finite_json(w.profile_scale));
        m.insert("wind_at_ref_height".into(), ref_height_wind_json(w));
    }
    m
}

/// `wind_at_ref_height` of summary.json, dispersion_meta.json and dispersion_summary.json (profile winds only):
/// the nominal profile wind at `wind.ref_height`, `{"height": m, "speed": m/s, "direction_deg": deg it blows from}`.
/// With `h_lim` = `wind.ref_height`, the keep-out step 1 gives `v_max = W * V_lim / speed` (W = `wind_speed`).
fn ref_height_wind_json(w: &sim::Wind) -> serde_json::Value {
    let (speed, direction) = w.at_ref_height();
    serde_json::json!({ "height": finite_json(w.ref_height), "speed": finite_json(speed), "direction_deg": finite_json(direction) })
}

/// Prints the nominal profile wind at `wind.ref_height` (plain and rich output, profile winds only).
fn print_ref_height_wind(w: &sim::Wind) {
    if w.model == sim::WindModel::Profile && ui().mode != ui::Mode::Quiet {
        let (speed, direction) = w.at_ref_height();
        println!("  profile wind at wind.ref_height = {} m: {speed:.2} m/s from {direction:.0} deg (mean wind {:.2} m/s)", w.ref_height, w.speed);
    }
}

/// summary.json: the flight summary plus `landed`, the run's `config_hash` and the sanity `warnings`.
fn summary_json(cfg: &Config, s: &Summary, warnings: &[String]) -> Result<serde_json::Value> {
    let mut json = serde_json::to_value(s)?;
    json["landed"] = s.landed().into();
    // Smallest static margin of the flight, including the rail exit (the rail-exit value alone when
    // `min_stability_cal` is null because the airspeed never exceeded 10 m/s); `stable` is false when it is
    // negative and null when the static stability could not be evaluated (`stability_unknown` says why).
    let margin = s.static_margin_min();
    json["static_margin_min_cal"] = margin.is_finite().then_some(margin).map_or(serde_json::Value::Null, Into::into);
    json["stable"] = s.stability().as_bool().into();
    json["fell_broadside"] = s.fell_broadside().into();
    json["max_time"] = cfg.sim.max_time.into();
    // The plots take the altitude from `up` (flat Earth: the integrated height) or from `alt` (ECEF).
    json["earth_model"] = serde_json::to_value(cfg.earth.model)?;
    json["wind_model"] = serde_json::to_value(cfg.wind.model)?;
    json["config_hash"] = run_hash(cfg, RunKind::Flight).into();
    json["warnings"] = stored_warnings(cfg, warnings);
    Ok(json)
}

/// The `warnings` array of summary.json, dispersion_meta.json and dispersion_summary.json: the
/// findings of the configuration loader (keys without effect, repeated `--set` keys; printed when the
/// configuration is read) followed by the run's own `warnings`.
fn stored_warnings(cfg: &Config, warnings: &[String]) -> serde_json::Value {
    serde_json::json!(cfg.load_warnings.iter().chain(warnings).collect::<Vec<_>>())
}

/// Writes `ignisyeet.kml`: the parts given are used as they are, the others are read back from the
/// output files already in the output directory (a missing part is left out, an unreadable one is
/// noted in plain mode).
fn write_kml(cfg: &Config, mut parts: kml::Parts, skip_flight: bool) -> Result<()> {
    if !cfg.output.kml {
        return Ok(());
    }
    let u = ui();
    let dir = cfg.out_dir();
    // A file of an earlier run with a different configuration is stale: it is left out and always reported.
    let note = |what: &str, e: String| {
        let stale = e.starts_with(kml::STALE);
        let code = if stale { "IY-O539" } else { "IY-O540" };
        let msg = format!("[{code}] KML: {what} left out ({e})");
        match u.mode {
            ui::Mode::Plain if stale => u.warn(msg),
            ui::Mode::Plain => println!("  {msg}"),
            ui::Mode::Rich => u.warn(msg),
            ui::Mode::Quiet if stale => eprintln!("{}", ui::warning_line(&msg)),
            ui::Mode::Quiet => {}
        }
    };
    if parts.flight.is_none() && !skip_flight {
        match kml::load_flight(&dir, &run_hash(cfg, RunKind::Flight)) {
            Ok(f) => parts.flight = f,
            Err(e) => note("flight", e),
        }
    }
    if parts.wind_grid.is_none() {
        match kml::load_wind_grid(&dir, &run_hash(cfg, RunKind::WindGrid)) {
            Ok(w) => parts.wind_grid = w,
            Err(e) => note("wind grid", e),
        }
    }
    if parts.monte_carlo.is_none() {
        match kml::load_monte_carlo(&dir, &run_hash(cfg, RunKind::MonteCarlo)) {
            Ok(m) => parts.monte_carlo = m,
            Err(e) => note("Monte Carlo", e),
        }
    }
    let path = out_path(cfg, KML_FILE)?;
    outfile::write(&path, kml::combined(&cfg.launch, &parts))?;
    if u.plain() {
        println!("  -> {}", path.display());
    }
    Ok(())
}

fn write_trajectory(path: &Path, samples: &[sim::flight::Sample]) -> Result<()> {
    outfile::write_with(path, |f| write_trajectory_to(f, samples))
}

fn write_trajectory_to(f: &mut impl Write, samples: &[sim::flight::Sample]) -> Result<()> {
    writeln!(f, "t,phase,east,north,up,lat,lon,alt,vel_e,vel_n,vel_u,airspeed,mach,alpha_deg,thrust,mass,x_cg,x_cp,stability_cal,dyn_pressure,cn,ca,pitch_deg,heading_deg,wx,wy,wz,beta_deg,roll_rate,cl,cy")?;
    for s in samples {
        let phase = match s.phase {
            sim::flight::Phase::Rail => "rail",
            sim::flight::Phase::Free => "free",
            sim::flight::Phase::Parachute => "parachute",
        };
        writeln!(
            f,
            "{:.4},{phase},{:.3},{:.3},{:.3},{:.8},{:.8},{:.3},{:.4},{:.4},{:.4},{:.4},{:.5},{:.4},{:.3},{:.4},{:.5},{:.5},{:.4},{:.2},{:.5},{:.5},{:.4},{:.4},{:.5},{:.5},{:.5},{:.4},{:.5},{:.6},{:.5}",
            s.t, s.east, s.north, s.up, s.lat, s.lon, s.alt, s.vel_e, s.vel_n, s.vel_u, s.airspeed, s.mach, s.alpha_deg, s.thrust, s.mass,
            s.x_cg, s.x_cp, s.stability_cal, s.dyn_pressure, s.cn, s.ca, s.pitch_deg, s.heading_deg, s.wx, s.wy, s.wz, s.beta_deg, s.roll_rate, s.cl, s.cy
        )?;
    }
    Ok(())
}

const DISP_T: &str = "  {spinner:.cyan} {prefix:<12.bold} {bar} {pos}/{len} {percent:>3}%  {rate:.dim}  {elapsed:.dim}  ETA {eta_safe:.yellow}\n      {msg}";

/// Template key `{rate}`: finished runs per second.
fn rate_key(st: indicatif::ProgressStyle) -> indicatif::ProgressStyle {
    st.with_key("rate", |s: &indicatif::ProgressState, w: &mut dyn std::fmt::Write| {
        let _ = write!(w, "{:.0}/s", s.per_sec());
    })
}

/// Tracks the farthest landing per descent mode and the progress message built from it.
struct FarthestLanding {
    max: std::sync::Mutex<[f64; 2]>,
}

impl FarthestLanding {
    fn new() -> Self {
        Self { max: std::sync::Mutex::new([0.0; 2]) }
    }
    fn update(&self, descent: Descent, d: f64) -> String {
        use console::style;
        let mut m = self.max.lock().unwrap();
        let i = (descent == Descent::Parachute) as usize;
        if d.is_finite() && d > m[i] {
            m[i] = d;
        }
        let par = if m[1] > 0.0 { format!("   {} {:.0} m", style("parachute").green(), m[1]) } else { String::new() };
        format!("max landing distance so far:  {} {:.0} m{par}", style("ballistic").red(), m[0])
    }
}

/// Largest reference wind speed of a dispersion study [m/s]: the largest wind-grid speed, or for Monte Carlo the
/// nominal speed plus two sigma of the wind-speed perturbation. For a wind profile the speeds are mean speeds of the
/// scaled profile and the nominal speed is the mean of the profile as flown (`wind.speed` is ignored).
fn reference_wind_speed(cfg: &Config) -> f64 {
    match cfg.dispersion.mode {
        sim::DispersionMode::WindGrid => cfg.dispersion.wind_speeds.iter().copied().fold(0.0, f64::max),
        sim::DispersionMode::MonteCarlo => {
            let nominal = if cfg.wind.model == sim::WindModel::Profile {
                sim::Wind::from_config(&cfg.wind_config()).map_or(cfg.wind.speed, |w| w.speed)
            } else {
                cfg.wind.speed
            };
            nominal + 2.0 * cfg.dispersion.monte_carlo.wind_speed
        }
    }
}

/// Warnings of the nominal configuration: body size, and stability, wind-model validity and landing of the nominal flight.
/// Also returns the summary of the nominal ballistic flight (None when it failed).
fn nominal_warnings(cfg: &Config, p: &Prepared, base: &Simulation) -> (Vec<String>, Option<Summary>) {
    let mut w = p.geometry_warnings.clone();
    w.extend(p.research.as_ref().map(research_warning));
    w.extend(size_warnings(cfg, p.table.meta.length, p.table.meta.ref_diameter));
    w.extend(grid_warnings(cfg));
    let ref_speed = reference_wind_speed(cfg);
    let mut nominal = None;
    match base.run(Descent::Ballistic, false) {
        Ok(r) => {
            w.extend(flight_warnings_at(cfg, &r.summary, Some(ref_speed)));
            w.extend(dispersion_thrust_line_warning(cfg, base, &r.summary));
            nominal = Some(r.summary);
        }
        Err(e) => w.push(format!("[IY-O529] the nominal flight could not be simulated ({e:#}): stability and wind-model checks were skipped")),
    }
    if cfg.recovery.enabled {
        // The parachute descent is flown as well: it may never deploy or land too fast.
        if let Ok(r) = base.run(Descent::Parachute, false) {
            w.extend(parachute_warnings(cfg, &r.summary));
        }
    }
    (w, nominal)
}

/// Rail exit speed [m/s] of the nominal flight below which `dispersion` takes the flight as sensitive to the disturbances
/// near the rail exit (IY-O571), whatever the thrust-line check gives.
const DISPERSION_SLOW_RAIL_EXIT_SPEED: f64 = 25.0;

/// IY-O571: a dispersion study of a flight that is sensitive to the disturbances near the rail exit, when the study leaves
/// the thrust-line error out: the wind grid always (it flies the nominal rocket), the Monte Carlo when it draws no thrust
/// misalignment. The flight `nominal` (the nominal ballistic flight of `base`) is sensitive when the thrust-line check of
/// `sim` crosses its threshold or its rail exit speed is below [`DISPERSION_SLOW_RAIL_EXIT_SPEED`]. None when the check is
/// switched off (`sim.thrust_line_check.enabled = false`) or neither holds.
fn dispersion_thrust_line_warning(cfg: &Config, base: &Simulation, nominal: &Summary) -> Option<String> {
    let c = &cfg.sim.thrust_line_check;
    let mc = cfg.dispersion.mode == sim::DispersionMode::MonteCarlo;
    if !c.enabled || (mc && cfg.dispersion.monte_carlo.thrust_misalignment_deg > 0.0) {
        return None;
    }
    dispersion_thrust_line_message(cfg, configured_thrust_line_check(cfg, base, nominal.apogee), nominal.rail_exit_speed)
}

/// The text of IY-O571 for the thrust-line check `range` (None when it failed) and the rail exit speed `rail_exit_speed`
/// [m/s] of the nominal flight; None when neither makes the flight sensitive. The caller has checked that the check is on
/// and that the study leaves the thrust-line error out.
fn dispersion_thrust_line_message(cfg: &Config, range: Option<[f64; 2]>, rail_exit_speed: f64) -> Option<String> {
    let c = &cfg.sim.thrust_line_check;
    let mut reasons = Vec::new();
    if let Some([lo, hi]) = range {
        if 100.0 * lo.abs().max(hi.abs()) > c.warn_percent {
            reasons.push(format!(
                "a thrust-line tilt of {} deg changes the nominal apogee by {:+.1} to {:+.1} %, more than {} %",
                c.tilt_deg,
                100.0 * lo,
                100.0 * hi,
                c.warn_percent
            ));
        }
    }
    let v = rail_exit_speed;
    if v.is_finite() && v > 0.0 && v < DISPERSION_SLOW_RAIL_EXIT_SPEED {
        reasons.push(format!(
            "the nominal rail exit speed {} m/s is below {DISPERSION_SLOW_RAIL_EXIT_SPEED:.0} m/s",
            fmt_vs(v, DISPERSION_SLOW_RAIL_EXIT_SPEED, 1)
        ));
    }
    if reasons.is_empty() {
        return None;
    }
    let mc = cfg.dispersion.mode == sim::DispersionMode::MonteCarlo;
    let study = if mc {
        "dispersion.monte_carlo.thrust_misalignment_deg = 0, so the Monte Carlo leaves out the thrust-line error"
    } else {
        "the wind grid flies the nominal rocket and leaves out the thrust-line error"
    };
    let fix = if mc { "draw a thrust misalignment" } else { "use dispersion.mode = \"monte_carlo\" with a thrust misalignment" };
    Some(format!(
        "[IY-O571] {}, but {study} and the disturbances near the rail exit: the landing dispersion comes out too narrow; {fix} (dispersion.monte_carlo.thrust_misalignment_deg, of the order of 1 deg for a slow rail exit)",
        reasons.join(", and ")
    ))
}

/// `stable`, `static_margin_min_cal` and `stability_unknown` of the nominal flight for the dispersion JSON files
/// (`stable` null when the nominal flight failed or its static stability could not be evaluated).
fn stability_json(nominal: Option<&Summary>) -> serde_json::Value {
    let m = nominal.map(Summary::static_margin_min).filter(|m| m.is_finite());
    let st = nominal.map(Summary::stability);
    let unknown = match &st {
        Some(Stability::Unknown(why)) => Some(why.clone()),
        _ => None,
    };
    serde_json::json!({ "stable": st.and_then(|s| s.as_bool()), "static_margin_min_cal": m, "stability_unknown": unknown })
}

/// The exit-status-3 message of the nominal flight's static stability (None when it is stable or failed).
fn nominal_stability_reason(nominal: Option<&Summary>) -> Option<String> {
    nominal.and_then(stability_reason)
}

/// Static stability of the runs of one descent mode of a dispersion study.
struct Instability {
    mode: Descent,
    /// Runs of this mode (failed ones included).
    total: usize,
    /// Runs whose smallest static margin is negative.
    unstable: usize,
    /// Runs whose static stability could not be evaluated (and that are not unstable).
    unknown: usize,
    /// The reason of the first run with unknown stability.
    first_unknown: Option<String>,
    /// Smallest static margin over the runs \[cal\] (NaN when none has one).
    worst: f64,
    /// Ballistic runs that fell broadside, see [`Summary::fell_broadside`].
    broadside: usize,
    /// Runs whose ascent passed angles of attack where the table is statically unstable, see [`sim::flight::UnstableAngle`].
    unstable_angle: usize,
}

/// Counts, per descent mode (in order of appearance), the runs with a negative static margin (the smaller of the
/// free-flight minimum and the margin at rail exit) and those whose static stability could not be evaluated. A run
/// without a summary (failed) counts in `total` only.
fn instability<'a>(runs: impl IntoIterator<Item = (Descent, Option<&'a Summary>)>) -> Vec<Instability> {
    let mut v: Vec<Instability> = Vec::new();
    for (mode, s) in runs {
        let i = v.iter().position(|x| x.mode == mode).unwrap_or_else(|| {
            v.push(Instability { mode, total: 0, unstable: 0, unknown: 0, first_unknown: None, worst: f64::NAN, broadside: 0, unstable_angle: 0 });
            v.len() - 1
        });
        let x = &mut v[i];
        x.total += 1;
        let Some(s) = s else { continue };
        if mode == Descent::Ballistic && s.fell_broadside() {
            x.broadside += 1;
        }
        if s.unstable_angle.is_some() {
            x.unstable_angle += 1;
        }
        let m = s.static_margin_min();
        if m.is_finite() {
            x.worst = if x.worst.is_finite() { x.worst.min(m) } else { m };
        }
        match s.stability() {
            Stability::Stable => {}
            Stability::Unstable(_) => x.unstable += 1,
            Stability::Unknown(why) => {
                x.unknown += 1;
                x.first_unknown.get_or_insert(why);
            }
        }
    }
    v
}

/// Whether a run is statically stable (smallest static margin >= 0); None when its static stability could not
/// be evaluated.
fn stable_flag(s: &Summary) -> Option<bool> {
    s.stability().as_bool()
}

/// `unstable` and `stability_unknown_runs` (counts) and `unstable_min_static_margin_cal` (smallest margin) of each
/// descent mode for the dispersion JSON files.
fn instability_json(v: &[Instability]) -> serde_json::Value {
    let mut unstable = serde_json::Map::new();
    let mut unknown = serde_json::Map::new();
    let mut worst = serde_json::Map::new();
    let mut broadside = serde_json::Map::new();
    let mut unstable_angle = serde_json::Map::new();
    for x in v {
        if x.unstable_angle > 0 {
            unstable_angle.insert(descent_name(x.mode).into(), x.unstable_angle.into());
        }
        if x.mode == Descent::Ballistic {
            broadside.insert(descent_name(x.mode).into(), x.broadside.into());
        }
        unstable.insert(descent_name(x.mode).into(), x.unstable.into());
        unknown.insert(descent_name(x.mode).into(), x.unknown.into());
        worst.insert(descent_name(x.mode).into(), x.worst.is_finite().then_some(x.worst).map_or(serde_json::Value::Null, Into::into));
    }
    let mut json =
        serde_json::json!({ "unstable": unstable, "stability_unknown_runs": unknown, "unstable_min_static_margin_cal": worst, "broadside_runs": broadside });
    // Written only when there are such runs, so the files of a study without them do not change.
    if !unstable_angle.is_empty() {
        json["unstable_angle_runs"] = unstable_angle.into();
    }
    json
}

/// One clause per descent mode with runs whose static stability could not be evaluated.
fn unknown_clauses(v: &[Instability], what: &str) -> Vec<String> {
    v.iter()
        .filter(|x| x.unknown > 0)
        .map(|x| {
            let why = x.first_unknown.as_deref().unwrap_or("");
            format!("{} of {} {what} ({}): static stability could not be evaluated (first: {why})", x.unknown, x.total, descent_name(x.mode))
        })
        .collect()
}

/// One clause per descent mode with unstable runs: "N of M \<what\> (mode) are statically UNSTABLE (min static margin down to X cal)".
fn instability_clauses(v: &[Instability], what: &str) -> Vec<String> {
    v.iter()
        .filter(|x| x.unstable > 0)
        .map(|x| {
            format!("{} of {} {what} ({}) are statically UNSTABLE (min static margin down to {:.2} cal)", x.unstable, x.total, descent_name(x.mode), x.worst)
        })
        .collect()
}

/// Warnings for the unstable runs of a dispersion study (they stay in the statistics) and for the runs whose static
/// stability could not be evaluated.
fn instability_warnings(v: &[Instability], what: &str) -> Vec<String> {
    instability_clauses(v, what)
        .into_iter()
        .map(|c| format!("[IY-O534] {c}: they are kept in the statistics (conservative), so the landing distances include tumbling flights"))
        .chain(unknown_clauses(v, what).into_iter().map(|c| format!("[IY-O535] {c}")))
        .chain(v.iter().filter(|x| x.broadside > 0).map(|x| {
            format!(
                "[IY-O536] {} of {} ballistic {what} fell broadside (angle of attack 60 to 120 deg for more than {:.0} s): the landing depends on the large-angle aerodynamics, which are not validated",
                x.broadside,
                x.total,
                sim::flight::BROADSIDE_LIMIT
            )
        }))
        .chain(v.iter().filter(|x| x.unstable_angle > 0).map(|x| {
            format!(
                "[IY-O573] {} of {} {what} ({}) passed angles of attack on the ascent where the coefficient table is statically unstable: these flights depend on the large-angle coefficients, which are not validated",
                x.unstable_angle,
                x.total,
                descent_name(x.mode)
            )
        }))
        .collect()
}

/// The exit-status-3 message for unstable runs and runs whose static stability could not be evaluated (None when
/// there are none).
fn instability_reason(v: &[Instability], what: &str, hint: &str) -> Option<String> {
    let c = instability_clauses(v, what);
    let u = unknown_clauses(v, what);
    if !c.is_empty() {
        let more = if u.is_empty() { String::new() } else { format!("; [IY-O026] {}", u.join("; ")) };
        Some(format!("{NOT_USABLE}: [IY-O025] {}: {hint}{more}", c.join("; ")))
    } else {
        (!u.is_empty()).then(|| format!("{NOT_USABLE}: [IY-O026] {}", u.join("; ")))
    }
}

/// Max landing distance line of one descent mode of the wind grid; `distances` are those of the cases that landed.
fn wind_grid_line(mode: Descent, distances: &[f64], cases: usize) -> String {
    let failed = cases - distances.len();
    let far = distances.iter().copied().fold(0.0, f64::max);
    if distances.is_empty() {
        format!("{mode:?}: NO CASE LANDED ({failed} of {cases} failed): no landing distance available")
    } else if failed > 0 {
        format!("{mode:?}: max landing distance \u{2265} {far:.1} m ({failed} of {cases} cases did not land: lower bound)")
    } else {
        format!("{mode:?}: max landing distance {far:.1} m")
    }
}

/// Removes the result files of an earlier `dispersion` run of the configured mode (wind grid: dispersion.csv and
/// dispersion_meta.json; Monte Carlo: dispersion_mc.csv and dispersion_summary.json) before the run starts, so
/// that a failed run leaves no results that look like its own (plot.py would draw them).
fn remove_stale_dispersion_outputs(cfg: &Config) {
    let names: [&str; 2] = if cfg.dispersion.mode == sim::DispersionMode::MonteCarlo {
        ["dispersion_mc.csv", "dispersion_summary.json"]
    } else {
        ["dispersion.csv", kml::WIND_GRID_META]
    };
    for name in names {
        let _ = std::fs::remove_file(cfg.out_dir().join(name));
    }
}

fn run_dispersion(cfg: &Config) -> Result<Option<String>> {
    let u = ui();
    // Before the table is built: a missing or invalid uncertainty table is reported at once. A table taken from another
    // output directory (`--aero-table`) brings its uncertainty table with it, so that file is looked for once it is in place.
    let early = if cfg.aero_table_source.is_none() { aero_uncertainty::load(cfg)? } else { None };
    let p = prepare(cfg)?;
    let unc = if cfg.aero_table_source.is_some() { aero_uncertainty::load(cfg)? } else { early };
    let base = simulation(cfg, &p)?;
    let (mut warnings, nominal) = nominal_warnings(cfg, &p, &base);
    if cfg.dispersion.mode == sim::DispersionMode::MonteCarlo {
        let base = Simulation { aero_unc: unc.as_ref().map(|l| sim::MachUncertainty { sigma: &l.table, draw: sim::AeroDraw::default() }), ..base };
        return run_monte_carlo(cfg, &p, &base, warnings, nominal.as_ref(), unc.as_ref());
    }
    let start = std::time::Instant::now();
    let total = sim::dispersion::wind_grid_runs(&cfg.dispersion, cfg.recovery.enabled);
    let (cases, detailed) = if u.progress_on() {
        let pb = u.bar_with(total as u64, "Wind grid", DISP_T, rate_key);
        let far = FarthestLanding::new();
        let r = sim::dispersion::run_wind_grid_detailed(&cfg.dispersion, &base, cfg.recovery.enabled, &|c, s| {
            pb.set_message(far.update(c.descent, s.landing_distance));
            pb.inc(1);
        });
        pb.finish_and_clear();
        r?
    } else {
        sim::dispersion::run_wind_grid_detailed(&cfg.dispersion, &base, cfg.recovery.enabled, &|_, _| {})?
    };
    let (results, errors) = split_wind_grid(&cases, detailed);
    let mut modes: Vec<Descent> = Vec::new();
    for c in &cases {
        if !modes.contains(&c.descent) {
            modes.push(c.descent);
        }
    }
    let failed = results.iter().filter(|s| !s.landed()).count();
    let errored = errors.iter().flatten().count();
    let not_landed = failed - errored;
    if not_landed > 0 {
        warnings.push(format!(
            "[IY-O530] {not_landed} of {} wind-grid cases did not land within sim.max_time = {} s: they are excluded from the landing distances, so the maximum landing distance is only a lower bound",
            results.len(),
            cfg.sim.max_time
        ));
    }
    if let Some(first) = errors.iter().flatten().next() {
        warnings.push(format!(
            "[IY-O531] {errored} of {} wind-grid cases failed with an error (e.g. {first}): they are excluded from the landing distances, so the maximum landing distance is only a lower bound",
            results.len()
        ));
    }
    warnings.extend(wind_grid_error_warnings(&cases, &errors));
    warnings.extend(wind_scale_warning(cfg, "wind grid", results.iter()));
    warnings.extend(profile_top_warning(
        cfg,
        "wind-grid cases",
        cases
            .iter()
            .zip(&results)
            .zip(&errors)
            .map(|((c, s), e)| ((c.wind_speed.to_bits(), c.wind_direction_deg.to_bits()), if e.is_none() { s.apogee } else { f64::NAN })),
    ));
    if errored > 0 {
        // Rebuild the lookup statistics from the cases that completed: a diverged state is not a flight.
        p.table.reset_out_of_range_stats();
        sim::dispersion::replay_wind_grid_ok(&base, &cases, &errors);
    }
    let range = p.table.out_of_range_stats();
    let quality = p.table.quality_stats();
    warnings.extend(range_warnings(&range, &p.table));
    warnings.extend(calibration::warnings(&p.table));
    let found = aero_quality::findings(&quality, &p.table);
    warnings.extend(found.warnings);
    warnings.extend(aero_quality::base_finding(&p.table, configured_cfd_base(cfg)));
    let angle = range_reason(&range, &p.table).or(found.not_usable);
    let instab = instability(cases.iter().zip(&results).zip(&errors).map(|((c, s), e)| (c.descent, e.is_none().then_some(s))));
    warnings.extend(instability_warnings(&instab, "wind-grid cases"));
    let path = out_path(cfg, "dispersion.csv")?;
    write_wind_grid_csv(&path, &results, &errors)?;
    let mut meta = serde_json::json!({ "config_hash": run_hash(cfg, RunKind::WindGrid), "flight_config_hash": run_hash(cfg, RunKind::Flight), "cases": results.len(), "failed": failed, "errored": errored, "warnings": stored_warnings(cfg, &warnings), "aero_table_range": aero_range_json(&range), "aero_quality": aero_quality::json(&quality, &p.table, &method_name(cfg)), "aero_uncertainty": aero_uncertainty::json_wind_grid() });
    calibration::record(cfg, &p.table, &mut meta);
    meta.as_object_mut().unwrap().extend(stability_json(nominal.as_ref()).as_object().unwrap().clone());
    meta.as_object_mut().unwrap().extend(instability_json(&instab).as_object().unwrap().clone());
    meta.as_object_mut().unwrap().extend(wind_json(&base.wind));
    let meta_path = out_path(cfg, kml::WIND_GRID_META)?;
    outfile::write(&meta_path, serde_json::to_string_pretty(&meta)?)?;
    u.done_line("Wind grid", &format!("{} cases, {failed} failed", results.len()), start.elapsed());
    if u.plain() {
        println!("Dispersion: {} cases in {:.2?} -> {}, {}", results.len(), start.elapsed(), path.display(), meta_path.display());
        for &m in &modes {
            let mine: Vec<&Summary> = results.iter().filter(|s| s.descent == m).collect();
            let landed: Vec<f64> = mine.iter().filter(|s| s.landed()).map(|s| s.landing_distance).collect();
            println!("  {}", wind_grid_line(m, &landed, mine.len()));
        }
    } else if u.rich() {
        println!();
        u.print_panel(&view::wind_grid_panel(&cases, &results, start.elapsed()));
    }
    print_ref_height_wind(&base.wind);
    print_warnings(&warnings);
    let incomplete = nominal_stability_reason(nominal.as_ref())
        .or(angle)
        .or_else(|| instability_reason(&instab, "wind-grid cases", "increase the static margin"))
        .or_else(|| (failed > 0).then(|| format!("[IY-O028] {failed} of {} wind-grid cases did not land", results.len())));
    if errored == results.len() {
        anyhow::bail!(
            "[IY-O011] all {errored} wind-grid cases failed with an error (first: {}); the results are in {}",
            errors.iter().flatten().next().map_or("", |e| e.as_str()),
            path.display()
        );
    }
    let (cases, results): (Vec<_>, Vec<_>) = cases.into_iter().zip(results).filter(|(_, s)| s.landed()).unzip();
    if results.is_empty() {
        if u.mode != ui::Mode::Quiet {
            println!("  KML: wind grid left out (no case landed)");
        }
        return Ok(incomplete);
    }
    write_kml(cfg, kml::Parts { wind_grid: Some(kml::WindGrid { cases, results }), ..Default::default() }, false)?;
    Ok(incomplete)
}

/// Splits the per-case results of the wind grid into summaries (a failed case becomes [`Summary::failed`],
/// which never counts as landed) and the error message of each failed case.
fn split_wind_grid(cases: &[sim::dispersion::Case], detailed: Vec<std::result::Result<Summary, String>>) -> (Vec<Summary>, Vec<Option<String>>) {
    cases
        .iter()
        .zip(detailed)
        .map(|(c, r)| match r {
            Ok(s) => (s, None),
            Err(e) => (Summary::failed(c.descent, c.wind_speed, c.wind_direction_deg), Some(e)),
        })
        .unzip()
}

/// Warnings naming the first failed wind-grid cases with their error (the rest are counted).
fn wind_grid_error_warnings(cases: &[sim::dispersion::Case], errors: &[Option<String>]) -> Vec<String> {
    const SHOWN: usize = 3;
    let failed: Vec<(&sim::dispersion::Case, &String)> = cases.iter().zip(errors).filter_map(|(c, e)| e.as_ref().map(|e| (c, e))).collect();
    let mut w: Vec<String> = failed
        .iter()
        .take(SHOWN)
        .map(|(c, e)| format!("[IY-O532] wind-grid case {} m/s from {:.0}\u{b0} ({}): {e}", c.wind_speed, c.wind_direction_deg, descent_name(c.descent)))
        .collect();
    if failed.len() > SHOWN {
        w.push(format!("[IY-O533] {} more wind-grid cases failed with an error (see the error column of dispersion.csv)", failed.len() - SHOWN));
    }
    w
}

/// A CSV field kept on one line (line breaks become spaces), quoted when it holds a comma or quote.
fn csv_field(s: &str) -> String {
    let s = s.replace(['\n', '\r'], " ");
    if s.contains([',', '"']) {
        format!("\"{}\"", s.replace('"', "\"\""))
    } else {
        s
    }
}

/// `broadside_time` cell of the dispersion CSV files ([`Summary::broadside_time`], s): empty for a failed run.
fn broadside_field(s: Option<&Summary>) -> String {
    s.map(|s| s.broadside_time).filter(|t| t.is_finite()).map_or(String::new(), |t| format!("{t:.2}"))
}

fn write_wind_grid_csv(path: &Path, results: &[sim::Summary], errors: &[Option<String>]) -> Result<()> {
    outfile::write_with(path, |f| write_wind_grid_csv_to(f, results, errors))
}

fn write_wind_grid_csv_to(f: &mut impl Write, results: &[sim::Summary], errors: &[Option<String>]) -> Result<()> {
    writeln!(f, "descent,wind_speed,wind_direction_deg,landing_east,landing_north,landing_lat,landing_lon,landing_distance,landing_time,landing_speed,apogee,apogee_time,max_mach,rail_exit_speed,min_stability_cal,landed,error,stable,broadside_time")?;
    for (s, e) in results.iter().zip(errors) {
        let mode = if s.descent == Descent::Ballistic { "ballistic" } else { "parachute" };
        writeln!(
            f,
            "{mode},{},{},{:.2},{:.2},{:.8},{:.8},{:.2},{:.2},{:.2},{:.2},{:.2},{:.4},{:.2},{:.3},{},{},{},{}",
            s.wind_speed,
            s.wind_direction_deg,
            s.landing_east,
            s.landing_north,
            s.landing_lat,
            s.landing_lon,
            s.landing_distance,
            s.landing_time,
            s.landing_speed,
            s.apogee,
            s.apogee_time,
            s.max_mach,
            s.rail_exit_speed,
            s.min_stability_cal,
            s.landed(),
            csv_field(e.as_deref().unwrap_or("")),
            stable_flag(s).map_or(String::new(), |b| b.to_string()),
            broadside_field(e.is_none().then_some(s))
        )?;
    }
    f.flush()?;
    Ok(())
}

/// Landed samples per descent mode below which the Monte Carlo statistics are reported as rough.
const MIN_LANDED_SAMPLES: usize = 30;

fn descent_name(d: Descent) -> &'static str {
    if d == Descent::Ballistic {
        "ballistic"
    } else {
        "parachute"
    }
}

fn run_monte_carlo(
    cfg: &Config,
    p: &Prepared,
    base: &Simulation,
    mut warnings: Vec<String>,
    nominal: Option<&Summary>,
    unc: Option<&aero_uncertainty::Loaded>,
) -> Result<Option<String>> {
    let u = ui();
    let start = std::time::Instant::now();
    let mc = &cfg.dispersion.monte_carlo;
    let r = if u.progress_on() {
        let total = mc.samples * if cfg.recovery.enabled { 2 } else { 1 };
        let pb = u.bar_with(total as u64, "Monte Carlo", DISP_T, rate_key);
        let far = FarthestLanding::new();
        let r = sim::dispersion::run_monte_carlo_with_progress(mc, base, cfg.recovery.enabled, &|row| {
            let d = row.result.as_ref().map_or(f64::NAN, |s| s.landing_distance);
            pb.set_message(far.update(row.descent, d));
            pb.inc(1);
        });
        pb.finish_and_clear();
        r?
    } else {
        sim::dispersion::run_monte_carlo(mc, base, cfg.recovery.enabled)?
    };
    let failed: usize = r.summary.descents.iter().map(|d| d.failed).sum();
    for d in r.summary.descents.iter().filter(|d| d.failed > 0) {
        warnings.push(format!(
            "[IY-O537] {:?}: {} of {} Monte Carlo samples did not land or failed ({} did not land within sim.max_time = {} s): the statistics are INCOMPLETE and the maximum landing distance is only a lower bound",
            d.descent, d.failed, r.summary.samples, d.not_landed, cfg.sim.max_time
        ));
    }
    warnings.extend(wind_scale_warning(cfg, "Monte Carlo sample", r.rows.iter().filter_map(|row| row.result.as_ref().ok())));
    warnings.extend(aero_sigma_warnings(cfg, &p.table));
    warnings.extend(calibration::scalar_warning(cfg, &p.table));
    if let Some(l) = unc {
        warnings.extend(aero_uncertainty::warnings(cfg, l, p.table.meta.length));
    }
    warnings.extend(profile_top_warning(
        cfg,
        "Monte Carlo samples",
        r.rows.iter().map(|row| ((row.sample as u64, 0), row.result.as_ref().map_or(f64::NAN, |s| s.apogee))),
    ));
    if r.rows.iter().any(|x| x.result.as_ref().err().is_some_and(|e| e != sim::dispersion::NOT_LANDED)) {
        // Rebuild the lookup statistics from the runs that completed: a diverged state is not a flight.
        p.table.reset_out_of_range_stats();
        // Samples that completed without landing are replayed as well (as for the wind grid).
        let completed: Vec<sim::dispersion::McRow> = r
            .rows
            .iter()
            .filter(|x| x.result.as_ref().err().is_none_or(|e| e == sim::dispersion::NOT_LANDED))
            .map(|x| sim::dispersion::McRow { result: Ok(x.result.clone().unwrap_or_else(|_| Summary::failed(x.descent, f64::NAN, f64::NAN))), ..x.clone() })
            .collect();
        sim::dispersion::replay_monte_carlo_ok(base, &completed);
    }
    let instab = instability(r.rows.iter().map(|x| (x.descent, x.result.as_ref().ok())));
    warnings.extend(instability_warnings(&instab, "Monte Carlo samples"));
    for d in r.summary.descents.iter().filter(|d| d.landing.n > 0 && d.landing.n < MIN_LANDED_SAMPLES) {
        warnings.push(format!("[IY-O538] {:?}: only {} landed samples: the statistics are rough", d.descent, d.landing.n));
    }
    let range = p.table.out_of_range_stats();
    let quality = p.table.quality_stats();
    warnings.extend(range_warnings(&range, &p.table));
    warnings.extend(calibration::warnings(&p.table));
    let found = aero_quality::findings(&quality, &p.table);
    warnings.extend(found.warnings);
    warnings.extend(aero_quality::base_finding(&p.table, configured_cfd_base(cfg)));
    let angle = range_reason(&range, &p.table).or(found.not_usable);
    let path = out_path(cfg, "dispersion_mc.csv")?;
    write_monte_carlo_csv(&path, &r.rows)?;
    let spath = out_path(cfg, "dispersion_summary.json")?;
    let mut json = serde_json::to_value(&r.summary)?;
    json["config_hash"] = run_hash(cfg, RunKind::MonteCarlo).into();
    // Lets the plots check that this run belongs to the same flight configuration as summary.json.
    json["flight_config_hash"] = run_hash(cfg, RunKind::Flight).into();
    json["warnings"] = stored_warnings(cfg, &warnings);
    calibration::record(cfg, &p.table, &mut json);
    json["aero_table_range"] = aero_range_json(&range);
    json["aero_quality"] = aero_quality::json(&quality, &p.table, &method_name(cfg));
    json["aero_uncertainty"] = aero_uncertainty::json(cfg, unc, &p.table.meta.source_hash);
    json.as_object_mut().unwrap().extend(stability_json(nominal).as_object().unwrap().clone());
    json.as_object_mut().unwrap().extend(instability_json(&instab).as_object().unwrap().clone());
    json.as_object_mut().unwrap().extend(wind_json(&base.wind));
    outfile::write(&spath, serde_json::to_string_pretty(&json)?)?;
    u.done_line("Monte Carlo", &format!("{} samples x {} descent modes", r.summary.samples, r.summary.descents.len()), start.elapsed());
    if let (Some(l), true) = (unc, u.mode != ui::Mode::Quiet) {
        println!("  Aero uncertainty: table {} ({} Mach rows, hash {})", l.path.display(), l.table.rows().len(), l.table.hash_hex());
    }
    if u.plain() {
        println!(
            "Monte Carlo: {} samples x {} descent modes in {:.2?} -> {}, {}",
            r.summary.samples,
            r.summary.descents.len(),
            start.elapsed(),
            path.display(),
            spath.display()
        );
        for d in &r.summary.descents {
            println!("  {:?}: {} ok, {} failed or did not land", d.descent, d.landing.n, d.failed);
            if !d.complete {
                println!("    STATISTICS INCOMPLETE: {} of {} samples are missing from them", d.failed, r.summary.samples);
            }
            if d.landing.n == 0 {
                println!("    no sample landed: no landing statistics available");
                continue;
            }
            let (e1, e3) = (d.landing.ellipse_1sigma, d.landing.ellipse_3sigma);
            let apogee_std = if d.apogee_std.is_finite() { format!("{:.1} m", d.apogee_std) } else { "n/a".to_string() };
            println!("    mean landing E {:.1} m, N {:.1} m; apogee {:.1} +- {apogee_std}", d.landing.mean_east, d.landing.mean_north, d.apogee_mean);
            if d.landing.n < 2 {
                println!("    1-sigma and 3-sigma ellipses: {}", view::ELLIPSE_NA);
            } else {
                println!(
                    "    1-sigma ellipse {:.1} x {:.1} m, 3-sigma {:.1} x {:.1} m, major axis bearing {:.0} deg",
                    e1.semi_major, e1.semi_minor, e3.semi_major, e3.semi_minor, e1.major_axis_bearing_deg
                );
            }
            if d.max_landing_distance_is_lower_bound {
                println!(
                    "    max landing distance \u{2265} {:.1} m ({} samples did not land or failed; sample {} is the farthest that landed)",
                    d.max_landing_distance,
                    d.failed,
                    d.max_landing_distance_sample.unwrap_or(0)
                );
            } else {
                println!("    max landing distance {:.1} m (sample {})", d.max_landing_distance, d.max_landing_distance_sample.unwrap_or(0));
            }
            let p999 = d.landing_distance_p999.map_or_else(|| view::P999_NA.to_string(), |p| format!("{p:.1} m"));
            println!(
                "    landing distance P50 {:.1} m, P90 {:.1} m, P99 {:.1} m, P99.9 {p999} (landed samples)",
                d.landing_distance_p50, d.landing_distance_p90, d.landing_distance_p99
            );
        }
    } else if u.rich() {
        println!();
        u.print_panel(&view::monte_carlo_panel(&r.summary, start.elapsed(), r.rows.len()));
    }
    print_ref_height_wind(&base.wind);
    print_warnings(&warnings);
    if r.summary.descents.iter().all(|d| d.landing.n == 0) {
        if u.mode != ui::Mode::Quiet {
            println!("  KML: Monte Carlo left out (no sample landed)");
        }
    } else {
        write_kml(
            cfg,
            kml::Parts { monte_carlo: Some(kml::MonteCarlo { rows: r.rows.clone(), stats: r.summary.descents.clone() }), ..Default::default() },
            false,
        )?;
    }
    for row in r.rows.iter().filter(|x| x.result.is_err()).take(3) {
        let msg = format!("[IY-O544] failed: sample {} ({}): {}", row.sample, descent_name(row.descent), row.result.as_ref().unwrap_err());
        match u.mode {
            ui::Mode::Plain => println!("{}", ui::warning_line(&msg)),
            ui::Mode::Rich => u.warn(msg),
            ui::Mode::Quiet => eprintln!("{}", ui::warning_line(&msg)),
        }
    }
    Ok(nominal_stability_reason(nominal)
        .or(angle)
        .or_else(|| instability_reason(&instab, "Monte Carlo samples", "increase the static margin or reduce the CG/aero sigmas"))
        .or_else(|| (failed > 0).then(|| format!("[IY-O029] {failed} Monte Carlo runs did not land or failed; the statistics are incomplete"))))
}

fn write_monte_carlo_csv(path: &Path, rows: &[sim::dispersion::McRow]) -> Result<()> {
    outfile::write_with(path, |f| write_monte_carlo_csv_to(f, rows))
}

fn write_monte_carlo_csv_to(f: &mut impl Write, rows: &[sim::dispersion::McRow]) -> Result<()> {
    // The standard normals of the uncertainty table come after the columns of every other study.
    let table_mode = rows.iter().any(|r| r.perturbation.aero_unc.is_some());
    writeln!(
        f,
        "sample,descent,status,thrust_scale,burn_time_scale,dry_mass,cg,cn_scale,ca_scale,elevation_deg,azimuth_deg,roll_deg,wind_speed_delta,wind_direction_deg_delta,parachute_cd_s_scale,\
wind_speed,wind_direction_deg,landing_east,landing_north,landing_lat,landing_lon,landing_distance,landing_time,landing_speed,apogee,apogee_time,max_mach,rail_exit_speed,min_stability_cal,\
thrust_misalignment_y_deg,thrust_misalignment_z_deg,thrust_offset_y,thrust_offset_z,fin_cant_deg,cg_lateral_y,cg_lateral_z,cl_scale,clp_scale,lag_scale,magnus_scale,cmq_scale,stable,broadside_time{}",
        if table_mode { ",aero_cn_z,aero_ca_z,aero_xcp_z" } else { "" }
    )?;
    for row in rows {
        let p = &row.perturbation;
        write!(
            f,
            "{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},",
            row.sample,
            descent_name(row.descent),
            if row.result.is_ok() { "ok" } else { "failed" },
            p.thrust_scale,
            p.burn_time_scale,
            p.dry_mass,
            p.cg,
            p.cn_scale,
            p.ca_scale,
            p.elevation_deg,
            p.azimuth_deg,
            p.roll_deg,
            p.wind_speed,
            p.wind_direction_deg,
            p.parachute_cd_s_scale
        )?;
        match &row.result {
            Ok(s) => write!(
                f,
                "{},{},{:.2},{:.2},{:.8},{:.8},{:.2},{:.2},{:.2},{:.2},{:.2},{:.4},{:.2},{:.3}",
                s.wind_speed,
                s.wind_direction_deg,
                s.landing_east,
                s.landing_north,
                s.landing_lat,
                s.landing_lon,
                s.landing_distance,
                s.landing_time,
                s.landing_speed,
                s.apogee,
                s.apogee_time,
                s.max_mach,
                s.rail_exit_speed,
                s.min_stability_cal
            )?,
            Err(_) => write!(f, ",,,,,,,,,,,,,")?,
        }
        writeln!(
            f,
            ",{},{},{},{},{},{},{},{},{},{},{},{},{},{}{}",
            p.misalignment_y_deg,
            p.misalignment_z_deg,
            p.offset_y,
            p.offset_z,
            p.fin_cant_deg,
            p.cg_lateral_y,
            p.cg_lateral_z,
            p.cl_scale,
            p.clp_scale,
            p.lag_scale,
            p.magnus_scale,
            p.cmq_scale,
            row.result.as_ref().ok().and_then(stable_flag).map_or(String::new(), |b| b.to_string()),
            broadside_field(row.result.as_ref().ok()),
            if table_mode { p.aero_unc.map_or(",,,".to_string(), |d| format!(",{},{},{}", d.cn, d.ca, d.xcp)) } else { String::new() }
        )?;
    }
    f.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_tmp::TempDir;

    #[test]
    fn cfd_check_counts_the_cases_the_rans_run_solves() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
        let text = include_str!("../../../examples/sample_rans.toml");
        let cfg = Config::from_value(toml::from_str(text).unwrap(), Some(&dir)).unwrap();
        assert!(geometry(&cfg).is_ok());
        let opt = &cfg.aero.cfd;
        let n = cfd_case_count(&cfg, opt);
        assert_eq!(n, 20);
        assert!(cfd::case::case_list(opt).len() < n, "the unresolved list still mirrors z");
    }

    #[test]
    fn makefile_reads_indented_and_quoted_output_dirs() {
        // Skipped where make is not installed.
        if std::process::Command::new("make").arg("--version").output().is_err() {
            return;
        }
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        let dir = TempDir::new("makefile");
        std::fs::create_dir_all(&dir).unwrap();
        // A second makefile instead of --eval, which GNU make 3.81 (macOS) does not have.
        let show = dir.join("show.mk");
        std::fs::write(&show, "show: ; @echo \"$(OUT)\"\n").unwrap();
        let cases = [
            ("[rocket]\nx = 1\n  [ output ]  # c\n  \"dir\" = \"res dir\"\n", "res dir"),
            ("[output]\ndir='lit'\n", "lit"),
            ("[output]\n\tdir\t= \"/abs/x\"   # comment\n", "/abs/x"),
            ("[output]\nkml = true\n[wind]\ndir = \"no\"\n", "out"),
            ("[output.sub]\ndir = \"no\"\n", "out"),
        ];
        for (i, (text, want)) in cases.iter().enumerate() {
            let cfg = dir.join(format!("c{i}.toml"));
            std::fs::write(&cfg, text).unwrap();
            let out = std::process::Command::new("make")
                .args(["-s", "--no-print-directory", "-f"])
                .arg(root.join("Makefile"))
                .arg("-f")
                .arg(&show)
                .arg("show")
                .arg(format!("CONFIG={}", cfg.display()))
                .output()
                .unwrap();
            let got = String::from_utf8_lossy(&out.stdout).trim_end().to_string();
            let want = if want.starts_with('/') { want.to_string() } else { format!("{}/{want}", dir.display()) };
            assert_eq!(got, want, "{text}");
        }
    }

    #[test]
    fn table_method_loads_external_table() {
        let dir = TempDir::new("cli_table_test");
        let meta = aero::table::TableMeta {
            source_hash: "ext".into(),
            ref_area: 0.01,
            ref_diameter: 0.1,
            length: 1.0,
            machs: vec![0.0, 1.0],
            alphas_deg: vec![0.0, 10.0],
            extrapolation: aero::Extrapolation::Clamp,
            ..Default::default()
        };
        AeroTable::from_fn(meta, |_, a| aero::AeroCoeffs { cn: a, ca_off: 0.5, xcp: 0.6, ..Default::default() }).save(&dir.join("cfd.csv")).unwrap();
        let text = include_str!("../../../examples/sample.toml").replace("method = \"barrowman\"", "method = \"table\"\ntable = \"cfd.csv\"");
        let mut cfg = Config::from_value(toml::from_str(&text).unwrap(), Some(&dir)).unwrap();
        let t = aero_table(&cfg, false).unwrap();
        assert_eq!(t.meta.source_hash, "ext");
        assert!((t.lookup(0.5, 5f64.to_radians()).cn - 5.0).abs() < 1e-6);
        // A panel table needs the STL, which this directory does not have.
        cfg.aero.method = config::AeroMethod::Panel;
        assert!(aero_table(&cfg, false).is_err());
    }

    #[test]
    fn external_table_without_lag_columns_gets_the_geometric_lag_sums() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
        let tmp = TempDir::new("cli_nolag");
        std::fs::create_dir_all(&tmp).unwrap();
        let meta = aero::table::TableMeta {
            source_hash: "ext".into(),
            ref_area: 0.01,
            ref_diameter: 0.1,
            length: 1.0,
            machs: vec![0.0, 1.0],
            alphas_deg: vec![0.0, 10.0],
            ..Default::default()
        };
        let csv = tmp.join("t.csv");
        AeroTable::from_fn(meta, |_, a| aero::AeroCoeffs {
            cn: a,
            ca_off: 0.5,
            xcp: 0.6,
            lag_l0: 1.0,
            lag_l1: 0.5,
            cl_delta: 1.0,
            clp: -5.0,
            ..Default::default()
        })
        .save(&csv)
        .unwrap();
        let text =
            include_str!("../../../examples/sample.toml").replace("method = \"barrowman\"", &format!("method = \"table\"\ntable = \"{}\"", csv.display()));
        let cfg = Config::from_value(toml::from_str(&text).unwrap(), Some(&dir)).unwrap();
        // With the lag and Magnus columns: no warning, the tabulated lag sums are used.
        let mut t = aero_table(&cfg, false).unwrap();
        assert!(fill_external_lag_terms(&cfg, &mut t).is_empty());
        assert_eq!(t.lookup(0.5, 0.0).lag_l0, 1.0);
        // Version 2 (without the lag, induced-roll and Magnus columns): the lag sums come from the
        // geometry with one warning; Magnus and induced roll stay 0.
        let text = std::fs::read_to_string(&csv).unwrap();
        let cut: String = text.lines().map(|l| l.split(',').take(12).collect::<Vec<_>>().join(",") + "\n").collect();
        std::fs::write(&csv, cut).unwrap();
        let t = aero_table(&cfg, false).unwrap();
        // On a Mach node of the table (the fin part follows the fin normal-force slope).
        let (l0, l1) = AeroModel::new(geometry(&cfg).unwrap(), aero_options(&cfg).unwrap()).lag_sums(1.0);
        let c = t.lookup(1.0, 0.0);
        assert!(l0 > 0.0 && (c.lag_l0 - l0).abs() < 1e-12 && (c.lag_l1 - l1).abs() < 1e-12, "{c:?}");
        assert_eq!((c.cl4, c.cnpa, c.cmpa), (0.0, 0.0, 0.0));
        let mut fresh = AeroTable::load(&csv).unwrap();
        assert_eq!(fill_external_lag_terms(&cfg, &mut fresh), vec![NO_LAG_COLUMNS_FILLED.to_string()]);
        assert!(NO_LAG_COLUMNS_FILLED.contains("filled from the geometry"));
        // Without a readable STL the lag sums stay 0, with the other warning.
        let mut nogeo = cfg.clone();
        nogeo.rocket.stl = Some(tmp.join("missing.stl"));
        let mut fresh = AeroTable::load(&csv).unwrap();
        assert_eq!(fill_external_lag_terms(&nogeo, &mut fresh), vec![NO_LAG_COLUMNS_NO_GEOMETRY.to_string()]);
        assert_eq!(fresh.lookup(0.5, 0.0).lag_l0, 0.0);
        // The Barrowman table is not external: nothing to fill.
        let barrowman = Config::from_value(toml::from_str(include_str!("../../../examples/sample.toml")).unwrap(), Some(&dir)).unwrap();
        let mut b = AeroTable::load(&csv).unwrap();
        assert!(fill_external_lag_terms(&barrowman, &mut b).is_empty());
        assert!(NO_LAG_COLUMNS_FILLED.contains("write lag_l0 and lag_l1 columns of 0"));
        // A current table with explicit zero lag columns (a measured damping) keeps them at zero.
        let meta = AeroTable::load(&csv).unwrap().meta;
        AeroTable::from_fn(meta, |_, a| aero::AeroCoeffs { cn: a, ca_off: 0.5, xcp: 0.6, cl_delta: 1.0, clp: -5.0, ..Default::default() }).save(&csv).unwrap();
        let mut z = aero_table(&cfg, false).unwrap();
        assert!(fill_external_lag_terms(&cfg, &mut z).is_empty());
        assert_eq!((z.lookup(1.0, 0.0).lag_l0, z.lookup(1.0, 0.0).lag_l1), (0.0, 0.0));
        // An induced roll without a recorded fin count: four fins are assumed, with a warning.
        let meta = AeroTable::load(&csv).unwrap().meta;
        assert_eq!(meta.fin_count, None);
        AeroTable::from_fn(meta, |_, a| aero::AeroCoeffs { cn: a, ca_off: 0.5, xcp: 0.6, cl4: 0.2, ..Default::default() }).save(&csv).unwrap();
        let mut c4 = AeroTable::load(&csv).unwrap();
        assert_eq!(fill_external_lag_terms(&cfg, &mut c4), vec![NO_FIN_COUNT.to_string()]);
    }

    #[test]
    fn panel_and_cfd_tables_get_the_lag_sums_of_the_geometry() {
        let (cfg, _g_cfg) = sample_config("lagfill");
        let g = geometry(&cfg).unwrap();
        let meta =
            aero::table::TableMeta { ref_area: 0.01, ref_diameter: 0.1, length: 1.5, machs: vec![0.0, 2.0], alphas_deg: vec![0.0, 10.0], ..Default::default() };
        let mut t = AeroTable::from_fn(meta, |_, a| aero::AeroCoeffs { cn: a, xcp: 0.6, ..Default::default() });
        assert!(!t.has_lag_terms());
        fill_lag_terms(&cfg, &g, &mut t).unwrap();
        let (l0, l1) = AeroModel::new(g, aero_options(&cfg).unwrap()).lag_sums(2.0);
        let c = t.lookup(2.0, 0.05);
        assert!(l0 > 0.0 && (c.lag_l0 - l0).abs() < 1e-12 && (c.lag_l1 - l1).abs() < 1e-12);
    }

    #[test]
    fn external_table_without_roll_terms_gets_barrowman_roll_terms() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
        let tmp = TempDir::new("cli_legacy");
        std::fs::create_dir_all(&tmp).unwrap();
        let meta = aero::table::TableMeta {
            source_hash: "ext".into(),
            ref_area: 0.01,
            ref_diameter: 0.1,
            length: 1.0,
            machs: vec![0.0, 1.0],
            alphas_deg: vec![0.0, 10.0],
            ..Default::default()
        };
        let csv = tmp.join("legacy.csv");
        AeroTable::from_fn(meta, |_, a| aero::AeroCoeffs { cn: a, ca_off: 0.5, xcp: 0.6, ..Default::default() }).save(&csv).unwrap();
        let text =
            include_str!("../../../examples/sample.toml").replace("method = \"barrowman\"", &format!("method = \"table\"\ntable = \"{}\"", csv.display()));
        let cfg = Config::from_value(toml::from_str(&text).unwrap(), Some(&dir)).unwrap();
        let t = aero_table(&cfg, false).unwrap();
        let c = t.lookup(0.5, 0.0);
        assert!(c.cl_delta > 0.0 && c.clp < 0.0, "{c:?}");
    }

    #[test]
    fn monte_carlo_csv_rows_match_the_header() {
        let mut rows = Vec::new();
        for ok in [true, false] {
            let result = if ok {
                let cfg = sample_summary();
                Ok(cfg)
            } else {
                Err("failed".to_string())
            };
            rows.push(sim::dispersion::McRow {
                sample: 0,
                descent: Descent::Ballistic,
                perturbation: sim::dispersion::Perturbation { cl_scale: 0.25, roll_deg: 1.5, ..Default::default() },
                result,
            });
        }
        let path_td = TempDir::new("mc_csv");
        let path = path_td.join("mc_csv.csv");
        write_monte_carlo_csv(&path, &rows).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let _ = std::fs::remove_file(&path);
        let lines: Vec<Vec<&str>> = text.lines().map(|l| l.split(',').collect()).collect();
        assert_eq!(lines.len(), 3);
        assert!(lines.iter().all(|l| l.len() == lines[0].len()), "{:?}", lines.iter().map(Vec::len).collect::<Vec<_>>());
        // New columns are appended at the end.
        let col = lines[0].iter().position(|c| *c == "cl_scale").unwrap();
        assert_eq!(col, lines[0].len() - 7);
        assert_eq!(&lines[0][col + 2..col + 5], ["lag_scale", "magnus_scale", "cmq_scale"]);
        assert_eq!(&lines[0][lines[0].len() - 2..], ["stable", "broadside_time"]);
        assert_eq!(lines[1][col], "0.25");
        // The roll change of the rail tilt follows the azimuth.
        let roll = lines[0].iter().position(|c| *c == "roll_deg").unwrap();
        assert_eq!((lines[0][roll - 1], lines[1][roll]), ("azimuth_deg", "1.5"));
    }

    fn sample_summary() -> sim::Summary {
        sim::Summary {
            descent: Descent::Ballistic,
            wind_speed: 1.0,
            wind_direction_deg: 2.0,
            rail_exit_time: 0.1,
            rail_exit_speed: 20.0,
            burnout_time: 2.0,
            max_speed: 100.0,
            max_mach: 0.3,
            max_dyn_pressure: 1.0,
            apogee_time: 10.0,
            apogee: 500.0,
            apogee_east: 1.0,
            apogee_north: 1.0,
            min_stability_cal: 2.0,
            stability_at_rail_exit: 2.0,
            static_margin_pitch_min_cal: 2.0,
            static_margin_yaw_min_cal: 2.0,
            static_margin_min_t: 1.0,
            static_margin_min_mach: 0.3,
            stability_unknown: None,
            broadside_time: 0.0,
            landing_time: 30.0,
            landing_east: 10.0,
            landing_north: 20.0,
            landing_lat: 35.0,
            landing_lon: 139.0,
            landing_distance: 22.0,
            landing_speed: 30.0,
            main_deploy_time: None,
            main_deploy_altitude: None,
            drogue_deploy_time: None,
            deploy_delayed: None,
            drogue_deploy_speed: None,
            drogue_deploy_q: None,
            main_deploy_speed: None,
            main_deploy_q: None,
            wind_scale: None,
            roll_resonance: None,
            tip_off: None,
            unstable_angle: None,
        }
    }

    fn summary_with_margin(margin: f64) -> sim::Summary {
        sim::Summary { min_stability_cal: margin, stability_at_rail_exit: 2.0, ..sample_summary() }
    }

    #[test]
    fn unstable_samples_are_counted_per_mode_and_make_the_run_unusable() {
        let ok = summary_with_margin(0.5);
        let bad = summary_with_margin(-0.28);
        let slightly = summary_with_margin(-0.1);
        let runs = vec![
            (Descent::Ballistic, Some(&ok)),
            (Descent::Ballistic, Some(&bad)),
            (Descent::Ballistic, None),
            (Descent::Ballistic, Some(&slightly)),
            (Descent::Parachute, Some(&ok)),
        ];
        let v = instability(runs);
        assert_eq!((v[0].total, v[0].unstable), (4, 2));
        assert_eq!((v[1].total, v[1].unstable), (1, 0));
        let j = instability_json(&v);
        assert_eq!(j["unstable"]["ballistic"], 2);
        assert_eq!(j["unstable"]["parachute"], 0);
        assert_eq!(j["unstable_min_static_margin_cal"]["ballistic"], -0.28);
        let msg = instability_reason(&v, "Monte Carlo samples", "increase the static margin or reduce the CG/aero sigmas").unwrap();
        assert_eq!(
            msg,
            "RESULTS NOT USABLE: [IY-O025] 2 of 4 Monte Carlo samples (ballistic) are statically UNSTABLE (min static margin down to -0.28 cal): increase the static margin or reduce the CG/aero sigmas"
        );
        let w = instability_warnings(&v, "Monte Carlo samples");
        assert!(
            w.len() == 1
                && w[0].starts_with("[IY-O534] 2 of 4 Monte Carlo samples (ballistic) are statically UNSTABLE")
                && w[0].contains("kept in the statistics"),
            "{w:?}"
        );
        assert!(instability_reason(&instability(vec![(Descent::Ballistic, Some(&ok))]), "x", "h").is_none());
        // the rail-exit margin counts as well
        let rail = sim::Summary { min_stability_cal: 1.0, stability_at_rail_exit: -0.2, ..sample_summary() };
        assert_eq!(stable_flag(&rail), Some(false));
        assert_eq!(stable_flag(&ok), Some(true));
    }

    #[test]
    fn dispersion_csv_files_carry_stable_and_broadside_columns() {
        let broad = |s: sim::Summary| sim::Summary { broadside_time: 12.5, ..s };
        let results = [broad(summary_with_margin(0.5)), broad(summary_with_margin(-0.3)), sim::Summary::failed(Descent::Ballistic, 1.0, 0.0)];
        let errors = [None, None, Some("boom".to_string())];
        let path_td = TempDir::new("grid_stable");
        let path = path_td.join("grid_stable.csv");
        write_wind_grid_csv(&path, &results, &errors).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        // `stable`, then `broadside_time` (appended last; empty for a failed run).
        let last2 = |text: &str| -> Vec<(String, String)> {
            text.lines()
                .map(|l| {
                    let mut it = l.rsplit(',');
                    let b = it.next().unwrap().to_string();
                    (it.next().unwrap().to_string(), b)
                })
                .collect()
        };
        let want = |b: &str| -> Vec<(String, String)> {
            [("stable", "broadside_time"), ("true", b), ("false", b), ("", "")].iter().map(|(x, y)| (x.to_string(), y.to_string())).collect()
        };
        assert_eq!(last2(&text), want("12.50"));
        let mc: Vec<sim::dispersion::McRow> = [Ok(broad(summary_with_margin(0.5))), Ok(broad(summary_with_margin(-0.3))), Err("x".to_string())]
            .into_iter()
            .map(|result| sim::dispersion::McRow { sample: 0, descent: Descent::Ballistic, perturbation: Default::default(), result })
            .collect();
        write_monte_carlo_csv(&path, &mc).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let _ = std::fs::remove_file(&path);
        assert_eq!(last2(&text), want("12.50"));
    }

    #[test]
    fn run_hash_covers_the_aero_table_sidecar() {
        let dir = TempDir::new("cli_sidecar");
        std::fs::create_dir_all(&dir).unwrap();
        let meta = aero::table::TableMeta {
            source_hash: "ext".into(),
            ref_area: 0.01,
            ref_diameter: 0.1,
            length: 1.0,
            machs: vec![0.0, 1.0],
            alphas_deg: vec![0.0, 10.0],
            ..Default::default()
        };
        let csv = dir.join("t.csv");
        AeroTable::from_fn(meta, |_, a| aero::AeroCoeffs { cn: a, ca_off: 0.5, xcp: 0.6, ..Default::default() }).save(&csv).unwrap();
        let text = include_str!("../../../examples/sample.toml").replace("method = \"barrowman\"", "method = \"table\"\ntable = \"t.csv\"");
        let cfg = Config::from_value(toml::from_str(&text).unwrap(), Some(&dir)).unwrap();
        let before = run_hash(&cfg, RunKind::Flight);
        let json = std::fs::read_to_string(csv.with_extension("json")).unwrap();
        assert!(json.contains("\"ref_area\": 0.01"), "{json}");
        std::fs::write(csv.with_extension("json"), json.replace("\"ref_area\": 0.01", "\"ref_area\": 0.02")).unwrap();
        assert_ne!(before, run_hash(&cfg, RunKind::Flight));
    }

    #[test]
    fn default_motor_position_is_checked_against_the_body() {
        let cfg = load_sample(include_str!("../../../examples/sample.toml"));
        assert!(cfg.motor.aft_x.is_none());
        check_motor_position(&cfg, 1.0, 0.5).unwrap();
        let e = check_motor_position(&cfg, 0.4, 0.5).unwrap_err().to_string();
        assert!(e.starts_with("[IY-O007] the motor (0.5000 m) is longer than the body (0.4000 m)"), "{e}");
        assert!(!e.contains("must be between"), "{e}");
        let e = check_motor_position(&cfg, 0.8, 0.5).map(|_| ()).and_then(|_| {
            let mut c = load_sample(include_str!("../../../examples/sample.toml"));
            c.motor.aft_x = Some(0.3);
            check_motor_position(&c, 0.8, 0.5)
        });
        let e = e.unwrap_err().to_string();
        assert!(e.starts_with("[IY-O008] motor.aft_x = 0.3 m puts the motor outside the body") && e.contains("must be between 0.5000 and 0.8000 m"), "{e}");
    }

    #[test]
    fn rail_exit_wind_warning_uses_the_reference_speed_of_the_study() {
        let mut cfg = load_sample(include_str!("../../../examples/sample.toml"));
        cfg.wind.model = sim::WindModel::Constant;
        cfg.wind.speed = 2.0;
        let ok = sim::Summary { rail_exit_speed: 20.0, ..summary_with_margin(2.0) };
        assert!(rail_exit_warnings_at(&cfg, &ok, Some(2.0)).is_empty());
        // 7 m/s against 20 m/s: atan(0.35) = 19.3 deg
        let w = rail_exit_warnings_at(&cfg, &ok, Some(7.0));
        assert!(w.len() == 1 && w[0].contains("wind angle of attack at rail exit is 19.3 deg (wind 7.0 m/s"), "{w:?}");
        assert!(flight_warnings_at(&cfg, &ok, Some(7.0)).iter().any(|w| w.contains("wind angle of attack at rail exit")));
        assert!(!flight_warnings(&cfg, &ok).iter().any(|w| w.contains("wind angle of attack")));
    }

    #[test]
    fn a_failed_sim_leaves_a_failure_marker_not_the_old_results() {
        let dir = TempDir::new("cli_stale");
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("trajectory.csv"), "old").unwrap();
        std::fs::write(dir.join("summary.json"), "{}").unwrap();
        let mut cfg = load_sample(include_str!("../../../examples/sample.toml"));
        cfg.output.dir = dir.to_path_buf();
        remove_stale_flight_outputs(&cfg);
        assert!(!dir.join("trajectory.csv").exists() && !dir.join("summary.json").exists());
        write_failure_marker(&cfg, &anyhow::anyhow!("state diverged"));
        let j: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(dir.join("summary.json")).unwrap()).unwrap();
        assert_eq!(j, serde_json::json!({ "failed": true, "error": "state diverged" }));
    }

    #[test]
    fn cfd_check_shows_the_memory_plan() {
        let p = cfd::RunPlan {
            ranks: 4,
            parallel: 3,
            bytes_per_case: 9_000_000_000,
            notes: vec![],
            memory: Some((30_000_000_000, "MemAvailable".into())),
            over_budget: None,
        };
        assert_eq!(
            cfd_plan_line(&p),
            "Resources: 4 ranks x 3 concurrent cases, about 9.0 GB per case (27.0 GB together), memory budget 30.0 GB (MemAvailable)"
        );
        assert!(cfd_plan_line(&cfd::RunPlan { memory: None, ..p }).ends_with("memory budget unknown (not checked)"));
    }

    #[test]
    fn resources_do_not_change_the_hash() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
        let text = include_str!("../../../examples/sample.toml");
        let load = |t: &str| Config::from_value(toml::from_str(t).unwrap(), Some(&dir)).unwrap();
        let a = load(text);
        let b = load(&text.replace("threads = 0 ", "threads = 1 ").replace("memory_gb = 0 ", "memory_gb = 4 ").replace("nice = 0 ", "nice = 5 "));
        assert_eq!((b.resources.threads, b.resources.nice), (1, 5));
        assert_eq!(source_hash(&a).unwrap(), source_hash(&b).unwrap());
    }

    #[test]
    fn step_file_bytes_are_part_of_the_cache_keys() {
        // Two copies of the sample STEP that differ in one byte of the header give different keys.
        let examples = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
        let dir = TempDir::new("step_hash");
        std::fs::create_dir_all(&dir).unwrap();
        let step = std::fs::read_to_string(examples.join("sample_rocket.step")).unwrap();
        std::fs::write(dir.join("a.step"), &step).unwrap();
        std::fs::write(dir.join("b.step"), step.replacen("Open CASCADE Model", "Open CASCADE Modex", 1)).unwrap();
        let text = include_str!("../../../examples/sample_step.toml");
        let load = |f: &str| {
            let t = text.replace("step_file = \"sample_rocket.step\"", &format!("step_file = \"{}\"", dir.join(f).display()));
            Config::from_value(toml::from_str(&t).unwrap(), Some(&examples)).unwrap()
        };
        let (a, b) = (load("a.step"), load("b.step"));
        assert_ne!(source_hash(&a).unwrap(), source_hash(&b).unwrap());
        assert_ne!(run_hash(&a, RunKind::Flight), run_hash(&b, RunKind::Flight));
    }

    fn load_sample(text: &str) -> Config {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
        Config::from_value(toml::from_str(text).unwrap(), Some(&dir)).unwrap()
    }

    #[test]
    fn cache_key_ignores_unused_blocks_and_cfd_resources_but_not_the_model() {
        let text = include_str!("../../../examples/sample.toml");
        let base = source_hash(&load_sample(text)).unwrap();
        // The flight-only sections do not touch the table: research disturbances and the thrust-line check.
        assert_eq!(base, source_hash(&load_sample(&format!("{text}\n{RESEARCH}"))).unwrap());
        assert_eq!(base, source_hash(&load_sample(&format!("{text}\n[sim.thrust_line_check]\nenabled = false\ntilt_deg = 2.0\n"))).unwrap());
        // Panel settings are not used by the Barrowman method.
        assert_eq!(base, source_hash(&load_sample(&text.replace("body_axial = 80", "body_axial = 90"))).unwrap());
        // A [aero.cfd] block is unused unless method = "cfd".
        let with_cfd = |extra: &str| format!("{text}\n[aero.cfd]\nmodel = \"rans\"\nmachs = [0.5, 2.0]\nalphas_deg = [0, 4]\n{extra}");
        let barrowman_cfd = source_hash(&load_sample(&with_cfd(""))).unwrap();
        assert_eq!(base, barrowman_cfd);
        // With method = "cfd" only the resource/path fields are ignored; physical settings are not.
        let cfd_text = |extra: &str| with_cfd(extra).replace("method = \"barrowman\"", "method = \"cfd\"");
        let plain = source_hash(&load_sample(&cfd_text(""))).unwrap();
        for resource in [
            "prefix = \"/opt/su2\"",
            "su2 = \"SU2_CFD2\"",
            "mpi = \"mpiexec\"",
            "ranks_per_case = 3",
            "parallel_cases = 2",
            "timeout_minutes = 5.0",
            "workdir = \"elsewhere\"",
        ] {
            assert_eq!(plain, source_hash(&load_sample(&cfd_text(resource))).unwrap(), "{resource}");
        }
        assert_ne!(plain, source_hash(&load_sample(&cfd_text("iterations = 77"))).unwrap());
        // The mesh refinement level changes the table; its default does not change the key of an existing configuration.
        assert_eq!(plain, source_hash(&load_sample(&cfd_text("size_factor = 1.0"))).unwrap());
        let fine = source_hash(&load_sample(&cfd_text("size_factor = 0.794"))).unwrap();
        assert_ne!(plain, fine);
        assert_ne!(fine, source_hash(&load_sample(&cfd_text("size_factor = 0.63"))).unwrap());
        assert_ne!(base, plain);
        // The aero settings of the Barrowman method still matter.
        assert_ne!(base, source_hash(&load_sample(&text.replace("mach_step = 0.02", "mach_step = 0.04"))).unwrap());
    }

    /// `examples/sample.toml` with `aero.fin_body_carryover = value` and `aero.method = method`.
    fn carryover_sample(method: &str, value: Option<&str>) -> Config {
        let mut text = include_str!("../../../examples/sample.toml").replace("method = \"barrowman\" ", &format!("method = \"{method}\" "));
        if let Some(v) = value {
            text = text.replace("mach_min = 0.0\n", &format!("mach_min = 0.0\nfin_body_carryover = \"{v}\"\n"));
            assert!(text.contains("\nfin_body_carryover = "));
        }
        if method == "cfd" {
            text.push_str("\n[aero.cfd]\nmodel = \"euler\"\nmachs = [0.5, 2.0]\nalphas_deg = [0, 4]\n");
        }
        load_sample(&text)
    }

    #[test]
    fn fin_body_carryover_changes_the_cache_key_of_a_component_build_up_table_only() {
        let base = carryover_sample("barrowman", None);
        let (none, slender) = (carryover_sample("barrowman", Some("none")), carryover_sample("barrowman", Some("slender")));
        assert_eq!(slender.aero.fin_body_carryover, aero::FinBodyCarryover::Slender);
        // Unset and "none" are the same table and the same run; "slender" is another table and another run.
        assert_eq!(source_hash(&base).unwrap(), source_hash(&none).unwrap());
        assert_eq!(run_hash(&base, RunKind::Flight), run_hash(&none, RunKind::Flight));
        assert_ne!(source_hash(&base).unwrap(), source_hash(&slender).unwrap());
        assert_ne!(run_hash(&base, RunKind::Flight), run_hash(&slender, RunKind::Flight));
        assert_eq!(aero_options(&base).unwrap().fin_body_carryover, aero::FinBodyCarryover::None);
        assert_eq!(aero_options(&slender).unwrap().fin_body_carryover, aero::FinBodyCarryover::Slender);
        // The panel method and CFD solve the interference themselves: the key reaches neither their component model (the
        // large-angle continuation, the damping, roll and lag terms) nor their cache key.
        for method in ["panel", "cfd"] {
            let (off, on) = (carryover_sample(method, None), carryover_sample(method, Some("slender")));
            assert_eq!(on.aero.fin_body_carryover, aero::FinBodyCarryover::Slender);
            assert_eq!(aero_options(&on).unwrap().fin_body_carryover, aero::FinBodyCarryover::None, "{method}");
            assert_eq!(source_hash(&off).unwrap(), source_hash(&on).unwrap(), "{method}");
        }
    }

    /// The Python prototype of the option (the component build-up model re-implemented from the extracted geometry of
    /// `examples/sample.toml`, with the slender-body factors and the lifting-line position added) gave these values. The
    /// prototype reproduces the default table to 1e-14, so the agreement here is that of two implementations of the
    /// same formulas.
    #[test]
    fn fin_body_carryover_reproduces_the_prototype_values_of_the_sample_rocket() {
        let cfg = carryover_sample("barrowman", Some("slender"));
        let model = AeroModel::new(geometry(&cfg).unwrap(), aero_options(&cfg).unwrap());
        let default = AeroModel::new(geometry(&cfg).unwrap(), AeroOptions::default());
        // (Mach, CN / alpha and xcp [m] at alpha = 1e-4 rad, CN and xcp at 4 deg, CN and xcp at 10 deg).
        let prototype = [
            (0.3, (14.9219658954, 1.2075371421), (1.1366452755, 1.1735818481), (3.1886977340, 1.1338871522)),
            (0.8, (15.6510074352, 1.2171242055), (1.1875419765, 1.1838581023), (3.3159394865, 1.1446109699)),
        ];
        for (mach, small, four, ten) in prototype {
            let (cn, x) = model.normal(mach, 1e-4);
            assert!((cn / 1e-4 - small.0).abs() < 1e-7 && (x - small.1).abs() < 1e-8, "M={mach}: {} at {x}", cn / 1e-4);
            for (deg, expect) in [(4.0f64, four), (10.0, ten)] {
                let (cn, x) = model.normal(mach, deg.to_radians());
                assert!((cn - expect.0).abs() < 1e-8 && (x - expect.1).abs() < 1e-8, "M={mach}, {deg} deg: {cn} at {x}");
            }
        }
        // The default model of the same geometry: 11.69 at 1.1629 m (Mach 0.3) and 12.24 at 1.1748 m (Mach 0.8).
        for (mach, cna, xcp) in [(0.3, 11.6922, 1.1629), (0.8, 12.2390, 1.1748)] {
            let (cn, x) = default.normal(mach, 1e-4);
            assert!((cn / 1e-4 - cna).abs() < 1e-3 && (x - xcp).abs() < 1e-4, "M={mach}: default {} at {x}", cn / 1e-4);
        }
        // The table carries the option in its provenance; a default table has no such record.
        let mut table = AeroTable::build(&model, "h".into(), cfg.aero.extrapolation);
        aero_quality::stamp(&mut table, "barrowman");
        let plain = serde_json::to_value(table.meta.provenance.as_ref().unwrap()).unwrap();
        assert!(plain.get("fin_body_carryover").is_none(), "{plain}");
        aero_quality::stamp_fin_body_carryover(&mut table, aero::FinBodyCarryover::None);
        assert_eq!(serde_json::to_value(table.meta.provenance.as_ref().unwrap()).unwrap(), plain);
        aero_quality::stamp_fin_body_carryover(&mut table, aero::FinBodyCarryover::Slender);
        assert_eq!(serde_json::to_value(table.meta.provenance.as_ref().unwrap()).unwrap()["fin_body_carryover"], "slender");
    }

    #[test]
    fn a_cfd_run_whose_table_cannot_be_built_still_writes_its_report_with_the_failed_cases_and_the_family_hash() {
        let tmp = TempDir::new("failed_table");
        std::fs::create_dir_all(&tmp).unwrap();
        let text = include_str!("../../../examples/sample.toml")
            .replace("dir = \"out\"", &format!("dir = \"{}\"", tmp.join("out").display()))
            .replace("method = \"barrowman\"", "method = \"cfd\"");
        let cfg = load_sample(&format!("{text}\n[aero.cfd]\nmodel = \"euler\"\nmachs = [0.5, 2.0]\nalphas_deg = [0, 4]\n"));
        let out_dir = cfg.out_dir();
        // The report the library returns in the error of a table that cannot be built: two failed cases of the edge Mach number.
        let report = cfd::CfdReport {
            cases: 4,
            failed: vec![(0.5, 0.0), (0.5, 4.0)],
            failed_cases: vec!["m0.500_a00.00".into(), "m0.500_a04.00".into()],
            table_kind: "axisymmetric".into(),
            warnings: vec!["[IY-F530] 1 of 4 cases ran past their stop decision".into()],
            ..Default::default()
        };
        let failure = cfd::TableFailure { message: "[IY-F004] all CFD cases at the lowest Mach number (0.5) failed".into(), report: Box::new(report) };
        record_failed_table(&cfg, &failure, &out_dir).unwrap();
        let written: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(out_dir.join("cfd_report.json")).unwrap()).unwrap();
        assert_eq!(written["failed_cases"], serde_json::json!(["m0.500_a00.00", "m0.500_a04.00"]));
        assert_eq!(written["family_hash"].as_str().unwrap(), family_hash(&cfg).unwrap());
        assert_eq!((written["cases"].as_u64(), written["table_kind"].as_str()), (Some(4), Some("axisymmetric")));
        assert!(written["warnings"][0].as_str().unwrap().starts_with("[IY-F530]"));
        // no table is written by this function
        assert!(!out_dir.join("aero_table.csv").exists());
    }

    #[test]
    fn the_unconverged_count_of_the_cfd_summary_line_is_that_of_the_nodes_of_the_table() {
        use cfd::convergence::{Classification, ConvergenceSummary, Status};
        let line = |report: &cfd::CfdReport| cfd_table_line(report, std::time::Duration::from_secs(5), Path::new("out/aero_table.csv"));
        // A case of Mach 2.35 with the classification `class` and, when it has a result, the acceptance flags of `done.json`
        // (converged, limit_cycle, stalled) and a RANS verdict when `rans`; without a result it failed with a history classified
        // `class`.
        let case = |alpha: f64, class: Status, flags: Option<(bool, bool, bool)>, rans: bool| {
            let class = Classification { status: class, ..Default::default() };
            let result = flags.map(|(converged, limit_cycle, stalled)| {
                let mut r: cfd::case::CaseResult = serde_json::from_value(serde_json::json!({
                    "input_hash": "h", "mach": 2.35, "alpha_deg": alpha, "coeffs": {"cn": 0.1, "ca": 0.3, "mom": 0.1}, "iterations": 500,
                    "converged": converged, "limit_cycle": limit_cycle, "stalled": stalled, "residual_first": -1.0, "residual_last": -8.0,
                    "wall_seconds": 1.0
                }))
                .unwrap();
                r.convergence = class.clone();
                r.reference_peak = rans.then_some(cfd::case::ResidualPeak { rho: -1.0, nu: -4.0 });
                r
            });
            let assessment = if result.is_none() { class } else { Classification::default() };
            cfd::runner::CaseOutcome { spec: cfd::case::CaseSpec::new(2.35, alpha), result, error: None, cached: false, warm: false, assessment }
        };
        let report = |cases: &[cfd::runner::CaseOutcome]| {
            let failed: Vec<&cfd::runner::CaseOutcome> = cases.iter().filter(|c| c.result.is_none()).collect();
            let unconverged: Vec<&cfd::runner::CaseOutcome> = cases.iter().filter(|c| cfd::unconverged_result(c)).collect();
            cfd::CfdReport {
                cases: cases.len(),
                failed: failed.iter().map(|c| (c.spec.mach, c.spec.alpha_deg)).collect(),
                failed_cases: failed.iter().map(|c| c.spec.dir_name()).collect(),
                unconverged: unconverged.iter().map(|c| (c.spec.mach, c.spec.alpha_deg)).collect(),
                unconverged_cases: unconverged.iter().map(|c| c.spec.dir_name()).collect(),
                convergence: ConvergenceSummary::from_cases(cases.iter().map(|c| (c.spec.dir_name(), c.convergence()))),
                mesh_cells: 209_052,
                ..Default::default()
            }
        };
        // Classified converged and converged by the runner: converged; an Euler case that stopped practically converged (status
        // `accepted`) with a history classified converged: converged as well.
        let r = report(&[
            case(0.0, Status::Converged, Some((true, false, false)), true),
            case(4.0, Status::Converged, Some((true, false, false)), true),
            case(2.0, Status::Converged, Some((false, false, false)), false),
        ]);
        assert!(line(&r).starts_with("Aero table: CFD, 3 cases (0 failed, 0 unconverged), 209052 cells"), "{}", line(&r));
        // Classified converged, but a RANS verdict that is not: a case kept without meeting the acceptance rule (`not_converged`)
        // and one accepted with a stalled residual. Both are unconverged for the nodes, and so for the line; the `CFD convergence`
        // line counts the classification alone. A kept Euler case classified `unfinished` is unconverged, one classified
        // `converged` is not. A failed case is failed, not unconverged as well, whatever its history was classified.
        let cases = [
            case(0.0, Status::Converged, Some((true, false, false)), true),
            case(1.0, Status::Converged, Some((false, false, false)), false),
            case(2.0, Status::Converged, Some((false, false, false)), true),
            case(4.0, Status::Converged, Some((false, true, true)), true),
            case(6.0, Status::Unfinished, Some((false, false, false)), false),
            case(8.0, Status::Stalled, None, true),
        ];
        let r = report(&cases);
        assert!(line(&r).starts_with("Aero table: CFD, 6 cases (1 failed, 3 unconverged),"), "{}", line(&r));
        assert_eq!(r.unconverged_cases, ["m2.350_a02.00", "m2.350_a04.00", "m2.350_a06.00"]);
        assert_eq!(r.convergence.counts.line(), "4 converged, 1 unfinished, 1 stalled, 0 limit_cycle, 0 diverged, 0 unknown");
        // The counts of the table record take the same status: 2 converged, 4 not converged (the 3 of the line and the failed case,
        // by the history it left), 1 of them failed.
        let c = cfd::quality::run_case_counts(&cases);
        assert_eq!((c.converged, c.unfinished, c.stalled, c.failed, c.unconverged()), (2, 2, 2, 1, 4));
    }

    #[test]
    fn family_hash_is_the_cache_key_without_the_refinement_level() {
        let text = include_str!("../../../examples/sample.toml");
        let cfd_text = |extra: &str| {
            format!("{text}\n[aero.cfd]\nmodel = \"euler\"\nmachs = [0.5, 2.0]\nalphas_deg = [0, 4]\n{extra}")
                .replace("method = \"barrowman\"", "method = \"cfd\"")
        };
        let fam = |extra: &str| family_hash(&load_sample(&cfd_text(extra))).unwrap();
        // the levels of a grid study share it, and a level 1 configuration keeps its cache key
        assert_eq!(fam(""), fam("size_factor = 0.794"));
        assert_eq!(fam("size_factor = 0.63"), fam("size_factor = 0.794"));
        assert_eq!(fam(""), source_hash(&load_sample(&cfd_text(""))).unwrap());
        assert_ne!(fam("size_factor = 0.794"), source_hash(&load_sample(&cfd_text("size_factor = 0.794"))).unwrap());
        // anything else that changes the table changes it
        assert_ne!(fam(""), fam("iterations = 77"));
        assert_ne!(fam("size_factor = 0.794"), fam("size_factor = 0.794\nwall_size = 0.01"));
        assert_ne!(fam(""), family_hash(&load_sample(&text.replace("mach_step = 0.02", "mach_step = 0.04"))).unwrap());
    }

    #[test]
    fn only_the_tables_of_rans_runs_of_several_mach_numbers_get_a_new_cache_key() {
        let text = include_str!("../../../examples/sample.toml");
        let cfd_cfg = |method: &str, model: &str, machs: &str| {
            let t = text.replace("method = \"barrowman\"", &format!("method = \"{method}\""));
            load_sample(&format!("{t}\n[aero.cfd]\nmodel = \"{model}\"\nmachs = {machs}\nalphas_deg = [0, 4]\n"))
        };
        let stamp = |c: &Config| aero_inputs(c).unwrap().get("cfd").and_then(|c| c.get("rans_mesh_layout")).cloned();
        // The layout of the RANS meshes is in the inputs of a CFD table of several Mach numbers and nowhere else.
        assert_eq!(stamp(&cfd_cfg("cfd", "rans", "[1.8, 2.4]")), Some(cfd::mesh::RANS_MESH_LAYOUT.into()));
        for (method, model, machs) in [("cfd", "rans", "[1.8]"), ("cfd", "euler", "[1.8, 2.4]"), ("cfd", "euler", "[1.8]"), ("barrowman", "rans", "[1.8, 2.4]")]
        {
            assert_eq!(stamp(&cfd_cfg(method, model, machs)), None, "{method} {model} {machs}");
        }
        // Barrowman and panel tables keep their keys, whatever the unused [aero.cfd] block says.
        let barrowman = |m: &str| cfd_cfg("barrowman", m, "[1.8, 2.4]");
        assert_eq!(source_hash(&barrowman("rans")).unwrap(), source_hash(&barrowman("euler")).unwrap());
    }

    #[test]
    fn the_rans_limiter_is_in_the_cache_key_of_rans_tables_and_nowhere_else() {
        let text = include_str!("../../../examples/sample.toml");
        let cfd_cfg = |method: &str, model: &str, machs: &str, extra: &str| {
            let t = text.replace("method = \"barrowman\"", &format!("method = \"{method}\""));
            load_sample(&format!("{t}\n[aero.cfd]\nmodel = \"{model}\"\nmachs = {machs}\nalphas_deg = [0, 4]\n{extra}\n"))
        };
        let both = |c: &Config| (source_hash(c).unwrap(), run_hash(c, RunKind::Flight));
        let inputs = |c: &Config| aero_inputs(c).unwrap().get("cfd").cloned().unwrap();
        for machs in ["[1.8, 2.4]", "[1.8]"] {
            // RANS: the limiter in effect decides the key, the key `limiter` itself is not hashed.
            let unset = cfd_cfg("cfd", "rans", machs, "");
            let venkat = cfd_cfg("cfd", "rans", machs, "limiter = \"venkatakrishnan\"");
            let edge = cfd_cfg("cfd", "rans", machs, "limiter = \"van_albada_edge\"");
            for c in [&unset, &venkat, &edge] {
                assert!(inputs(c).get("limiter").is_none(), "{machs}");
            }
            // The default limiter is the Venkatakrishnan limiter: unset and spelled out are one table, which carries the stamp.
            assert_eq!(inputs(&unset).get("rans_limiter"), Some(&serde_json::json!("venkatakrishnan")), "{machs}");
            assert_eq!(inputs(&unset), inputs(&venkat), "{machs}");
            assert_eq!(both(&unset), both(&venkat), "{machs}");
            // The Van Albada edge limiter, written out, is another table. It is the baseline of the stamp and adds nothing, so its
            // inputs are those of the formulation alone.
            assert!(inputs(&edge).get("rans_limiter").is_none(), "{machs}");
            let mut without = inputs(&unset);
            without.as_object_mut().unwrap().remove("rans_limiter");
            assert_eq!(without, inputs(&edge), "{machs}");
            assert_ne!(source_hash(&unset).unwrap(), source_hash(&edge).unwrap(), "{machs}");
            assert_ne!(run_hash(&unset, RunKind::Flight), run_hash(&edge, RunKind::Flight), "{machs}");
            // HLLC is another table (the scheme is in the options); its limiter follows the same rule.
            let hllc = cfd_cfg("cfd", "rans", machs, "scheme = \"hllc\"");
            let hllc_venkat = cfd_cfg("cfd", "rans", machs, "scheme = \"hllc\"\nlimiter = \"venkatakrishnan\"");
            let hllc_edge = cfd_cfg("cfd", "rans", machs, "scheme = \"hllc\"\nlimiter = \"van_albada_edge\"");
            assert_eq!(inputs(&hllc).get("rans_limiter"), Some(&serde_json::json!("venkatakrishnan")));
            assert_eq!(both(&hllc), both(&hllc_venkat), "{machs}");
            assert!(inputs(&hllc_edge).get("rans_limiter").is_none());
            assert_ne!(source_hash(&hllc).unwrap(), source_hash(&hllc_edge).unwrap());
            assert_ne!(source_hash(&hllc).unwrap(), source_hash(&unset).unwrap());
            // JST has no limiter: nothing is added, and the keys left out are a valid configuration.
            let jst = cfd_cfg("cfd", "rans", machs, "scheme = \"jst\"");
            assert!(inputs(&jst).get("rans_limiter").is_none() && inputs(&jst).get("rans_nondimensional").is_none());
            // Euler: an unset key, "venkatakrishnan" and either scheme add nothing, and the hashes do not see the key.
            let euler = cfd_cfg("cfd", "euler", machs, "");
            let euler_venkat = cfd_cfg("cfd", "euler", machs, "limiter = \"venkatakrishnan\"");
            assert!(inputs(&euler).get("rans_limiter").is_none() && inputs(&euler).get("limiter").is_none());
            assert_eq!(both(&euler), both(&euler_venkat), "{machs}");
            assert!(inputs(&cfd_cfg("cfd", "euler", machs, "scheme = \"hllc\"")).get("rans_limiter").is_none());
            // The Euler table and the RANS tables are different tables anyway.
            assert_ne!(source_hash(&euler).unwrap(), source_hash(&unset).unwrap());
        }
        // Barrowman and panel tables do not see the CFD block at all, whatever it says about the limiter.
        let plain = cfd_cfg("barrowman", "rans", "[1.8, 2.4]", "");
        let keyed = cfd_cfg("barrowman", "rans", "[1.8, 2.4]", "limiter = \"van_albada_edge\"");
        assert_eq!(both(&plain), both(&keyed));
        assert!(aero_inputs(&plain).unwrap().get("cfd").is_none());
        let plain = cfd_cfg("panel", "euler", "[1.8]", "");
        let keyed = cfd_cfg("panel", "euler", "[1.8]", "limiter = \"venkatakrishnan\"");
        assert_eq!(both(&plain), both(&keyed));
        assert!(aero_inputs(&plain).unwrap().get("cfd").is_none());
    }

    #[test]
    fn the_non_dimensional_formulation_is_in_the_cache_key_of_rans_tables_and_nowhere_else() {
        let text = include_str!("../../../examples/sample.toml");
        let cfd_text = |method: &str, model: &str, machs: &str, extra: &str| {
            let t = text.replace("method = \"barrowman\"", &format!("method = \"{method}\""));
            format!("{t}\n[aero.cfd]\nmodel = \"{model}\"\nmachs = {machs}\nalphas_deg = [0, 4]\n{extra}\n")
        };
        let cfd_cfg = |method: &str, model: &str, machs: &str, extra: &str| load_sample(&cfd_text(method, model, machs, extra));
        let both = |c: &Config| (source_hash(c).unwrap(), family_hash(c).unwrap(), run_hash(c, RunKind::Flight));
        let inputs = |c: &Config| aero_inputs(c).unwrap().get("cfd").cloned().unwrap();
        let stamp = |c: &Config| inputs(c).get("rans_nondimensional").cloned();
        for machs in ["[1.8, 2.4]", "[1.8]"] {
            let unset = cfd_cfg("cfd", "rans", machs, "");
            let on = cfd_cfg("cfd", "rans", machs, "nondimensional = true");
            let off = cfd_cfg("cfd", "rans", machs, "nondimensional = false");
            // The RANS default is the non-dimensional formulation: an unset key and `true` are one key and add one field; the
            // raw key is never hashed.
            assert_eq!(both(&unset), both(&on), "{machs}");
            assert_eq!(inputs(&unset), inputs(&on), "{machs}");
            for c in [&unset, &on, &off] {
                assert!(inputs(c).get("nondimensional").is_none(), "{machs}");
            }
            assert_eq!(stamp(&unset), Some(serde_json::json!(true)), "{machs}");
            assert_eq!(stamp(&on), Some(serde_json::json!(true)), "{machs}");
            // `false` (SI units) adds nothing and changes every key.
            assert_eq!(stamp(&off), None, "{machs}");
            let mut without = inputs(&unset);
            without.as_object_mut().unwrap().remove("rans_nondimensional");
            assert_eq!(without, inputs(&off), "{machs}");
            let (u, f) = (both(&unset), both(&off));
            assert!(u.0 != f.0 && u.1 != f.1 && u.2 != f.2, "{machs}");
            // It is independent of the discretisation keys: its own table in each combination.
            for extra in ["scheme = \"hllc\"", "limiter = \"venkatakrishnan\"", "limiter = \"van_albada_edge\""] {
                let (a, b) = (cfd_cfg("cfd", "rans", machs, extra), cfd_cfg("cfd", "rans", machs, &format!("{extra}\nnondimensional = false")));
                assert_ne!(both(&a).0, both(&b).0, "{machs} {extra}");
                assert_eq!(stamp(&a), Some(serde_json::json!(true)));
                assert_eq!(stamp(&b), None);
                let explicit_on = cfd_cfg("cfd", "rans", machs, &format!("{extra}\nnondimensional = true"));
                assert_eq!(explicit_on.aero.cfd.nondimensional, Some(true));
                assert_eq!(both(&a), both(&explicit_on), "{machs} {extra}");
            }
        }
        // JST: the key left out is a valid configuration in SI units, and the key `false` is the same table. An explicit `true` is
        // an error (IY-C143), as for Euler (IY-C142).
        let jst = cfd_cfg("cfd", "rans", "[1.8, 2.4]", "scheme = \"jst\"");
        assert!(!jst.aero.cfd.is_nondimensional() && stamp(&jst).is_none());
        assert_eq!(both(&jst), both(&cfd_cfg("cfd", "rans", "[1.8, 2.4]", "scheme = \"jst\"\nnondimensional = false")));
        let load_err = |t: String| {
            Config::from_value(toml::from_str(&t).unwrap(), Some(&std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples")))
                .unwrap_err()
                .to_string()
        };
        assert!(load_err(cfd_text("cfd", "rans", "[1.8, 2.4]", "scheme = \"jst\"\nnondimensional = true")).contains("[IY-C143]"));
        assert!(load_err(cfd_text("cfd", "euler", "[1.8, 2.4]", "nondimensional = true")).contains("[IY-C142]"));
        // Euler: an explicit `true` is refused, so no table of an Euler run can carry it; the keys of Euler runs stay as they were,
        // whatever the key says.
        let euler = cfd_cfg("cfd", "euler", "[1.8, 2.4]", "");
        assert_eq!(both(&euler), both(&cfd_cfg("cfd", "euler", "[1.8, 2.4]", "nondimensional = false")));
        assert!(stamp(&euler).is_none());
        // Barrowman and panel tables do not see the CFD block at all, whatever it says about the formulation.
        let plain = cfd_cfg("barrowman", "rans", "[1.8, 2.4]", "");
        let keyed = cfd_cfg("barrowman", "rans", "[1.8, 2.4]", "nondimensional = false");
        assert_eq!(both(&plain), both(&keyed));
        assert!(aero_inputs(&plain).unwrap().get("cfd").is_none() && aero_inputs(&keyed).unwrap().get("cfd").is_none());
        let plain = cfd_cfg("panel", "euler", "[1.8]", "");
        let keyed = cfd_cfg("panel", "euler", "[1.8]", "nondimensional = false");
        assert_eq!(both(&plain), both(&keyed));
    }

    /// The default keys are the settings the RANS numerics were verified with: a configuration that leaves them out has the key of
    /// the one that writes `limiter = "venkatakrishnan"` and `nondimensional = true` out, and the settings of the earlier defaults,
    /// written out, are their own tables with the inputs the earlier default had (no stamp of either key).
    #[test]
    fn the_rans_default_keys_are_those_of_the_written_out_default_and_the_old_settings_have_no_stamp() {
        let text = include_str!("../../../examples/sample.toml");
        let cfd_cfg = |extra: &str| {
            let t = text.replace("method = \"barrowman\"", "method = \"cfd\"");
            load_sample(&format!("{t}\n[aero.cfd]\nmodel = \"rans\"\nmachs = [1.8, 2.4]\nalphas_deg = [0, 4]\n{extra}\n"))
        };
        let both = |c: &Config| (source_hash(c).unwrap(), family_hash(c).unwrap(), run_hash(c, RunKind::Flight));
        let inputs = |c: &Config| aero_inputs(c).unwrap().get("cfd").cloned().unwrap();
        let default = cfd_cfg("");
        let written = cfd_cfg("limiter = \"venkatakrishnan\"\nnondimensional = true");
        assert_eq!(both(&default), both(&written));
        assert_eq!(inputs(&default), inputs(&written));
        let old = cfd_cfg("limiter = \"van_albada_edge\"\nnondimensional = false");
        let o = inputs(&old);
        assert!(o.get("rans_limiter").is_none() && o.get("rans_nondimensional").is_none() && o.get("limiter").is_none() && o.get("nondimensional").is_none());
        // The inputs of the old settings are the inputs of the default less the two stamps, and nothing else differs.
        let mut stripped = inputs(&default);
        for k in ["rans_limiter", "rans_nondimensional"] {
            stripped.as_object_mut().unwrap().remove(k).unwrap();
        }
        assert_eq!(stripped, o);
        let (d, e) = (both(&default), both(&old));
        assert!(d.0 != e.0 && d.1 != e.1 && d.2 != e.2);
        // Each key alone: one axis moves at a time.
        let edge_only = cfd_cfg("limiter = \"van_albada_edge\"");
        let si_only = cfd_cfg("nondimensional = false");
        assert_eq!(inputs(&edge_only).get("rans_nondimensional"), Some(&serde_json::json!(true)));
        assert!(inputs(&edge_only).get("rans_limiter").is_none());
        assert_eq!(inputs(&si_only).get("rans_limiter"), Some(&serde_json::json!("venkatakrishnan")));
        assert!(inputs(&si_only).get("rans_nondimensional").is_none());
        let all = [both(&default), both(&old), both(&edge_only), both(&si_only)];
        for i in 0..all.len() {
            for j in i + 1..all.len() {
                assert!(all[i].0 != all[j].0 && all[i].2 != all[j].2, "{i} {j}");
            }
        }
    }

    #[test]
    fn the_near_wake_box_is_in_the_cache_key_of_rans_tables_only_when_it_is_on() {
        let text = include_str!("../../../examples/sample.toml");
        let cfd_text = |method: &str, model: &str, extra: &str| {
            let t = text.replace("method = \"barrowman\"", &format!("method = \"{method}\""));
            format!("{t}\n[aero.cfd]\nmodel = \"{model}\"\nmachs = [1.8, 2.4]\nalphas_deg = [0, 4]\n{extra}\n")
        };
        let cfg = |method: &str, model: &str, extra: &str| load_sample(&cfd_text(method, model, extra));
        let keys = |c: &Config| (source_hash(c).unwrap(), family_hash(c).unwrap(), run_hash(c, RunKind::Flight));
        let inputs = |c: &Config| aero_inputs(c).unwrap().get("cfd").cloned().unwrap();
        // RANS: unset and `false` are today's key (nothing written, nothing stamped); `true` stamps every key.
        let (unset, off, on) = (cfg("cfd", "rans", ""), cfg("cfd", "rans", "wake_refinement = false"), cfg("cfd", "rans", "wake_refinement = true"));
        assert_eq!(keys(&unset), keys(&off));
        assert_eq!(inputs(&unset), inputs(&off));
        assert!(inputs(&unset).get("rans_wake_refinement").is_none() && inputs(&on).get("rans_wake_refinement") == Some(&serde_json::json!(true)));
        for c in [&unset, &off, &on] {
            assert!(inputs(c).get("wake_refinement").is_none(), "the raw key is never hashed");
        }
        let (u, w) = (keys(&unset), keys(&on));
        assert!(u.0 != w.0 && u.1 != w.1 && u.2 != w.2);
        // The stamp is the only difference of the inputs.
        let mut stamped = inputs(&on);
        stamped.as_object_mut().unwrap().remove("rans_wake_refinement");
        assert_eq!(stamped, inputs(&unset));
        // Euler: `true` is refused; `false` is the key without it. Barrowman tables do not see the CFD block.
        let examples = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
        let e = Config::from_value(toml::from_str(&cfd_text("cfd", "euler", "wake_refinement = true")).unwrap(), Some(&examples)).unwrap_err().to_string();
        assert!(e.contains("[IY-C146]"), "{e}");
        assert_eq!(keys(&cfg("cfd", "euler", "")), keys(&cfg("cfd", "euler", "wake_refinement = false")));
        assert_eq!(keys(&cfg("barrowman", "rans", "")), keys(&cfg("barrowman", "rans", "wake_refinement = true")));
        // The label of a table without a record follows the configuration that builds it.
        assert!(!configured_cfd_base(&on) && configured_cfd_base(&cfg("cfd", "rans", "rans_base = \"cfd\"")));
        assert!(!configured_cfd_base(&cfg("barrowman", "rans", "rans_base = \"cfd\"")));
    }

    #[test]
    fn the_recheck_keys_are_in_the_cache_key_of_rans_tables_only_when_they_differ_from_the_default() {
        let text = include_str!("../../../examples/sample.toml");
        let cfd_text = |model: &str, extra: &str| {
            let t = text.replace("method = \"barrowman\"", "method = \"cfd\"");
            format!("{t}\n[aero.cfd]\nmodel = \"{model}\"\nmachs = [1.8, 2.4]\nalphas_deg = [0, 4]\n{extra}\n")
        };
        let cfg = |model: &str, extra: &str| load_sample(&cfd_text(model, extra));
        // The verdict of a re-check changes which stored result the table takes, not the SU2 input of a case: the keys enter the
        // cache key of the table only, and only when they differ from the default.
        let unset = cfg("rans", "");
        let spelled = cfg("rans", "recheck_stalls = \"cold\"\nrecheck_match = \"table\"");
        assert_eq!(source_hash(&unset).unwrap(), source_hash(&spelled).unwrap());
        for extra in ["recheck_stalls = \"any\"", "recheck_match = \"full\""] {
            assert_ne!(source_hash(&unset).unwrap(), source_hash(&cfg("rans", extra)).unwrap(), "{extra}");
        }
        // Euler: a value other than the default is refused.
        let examples = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
        for (extra, code) in [("recheck_stalls = \"any\"", "[IY-C150]"), ("recheck_match = \"full\"", "[IY-C151]")] {
            let e = Config::from_value(toml::from_str(&cfd_text("euler", extra)).unwrap(), Some(&examples)).unwrap_err().to_string();
            assert!(e.contains(code), "{e}");
        }
    }

    #[test]
    fn the_fin_tip_refinement_is_in_the_cache_key_of_rans_tables_of_the_cad_b_rep_only() {
        let text = include_str!("../../../examples/sample.toml");
        let step = "surface = \"step\"\nstep_file = \"sample_rocket.step\"";
        let cfd_text = |method: &str, model: &str, extra: &str| {
            let t = text.replace("method = \"barrowman\"", &format!("method = \"{method}\""));
            format!("{t}\n[aero.cfd]\nmodel = \"{model}\"\nmachs = [1.8, 2.4]\nalphas_deg = [0, 4]\n{extra}\n")
        };
        let cfg = |method: &str, model: &str, extra: &str| load_sample(&cfd_text(method, model, extra));
        let keys = |c: &Config| (source_hash(c).unwrap(), family_hash(c).unwrap(), run_hash(c, RunKind::Flight));
        let inputs = |c: &Config| aero_inputs(c).unwrap().get("cfd").cloned().unwrap();
        let stamp = |c: &Config| inputs(c).get("rans_tip_refinement").cloned();
        // RANS on the CAD B-rep: unset and `true` are one setting with one field; `false` adds nothing.
        let unset = cfg("cfd", "rans", step);
        let on = cfg("cfd", "rans", &format!("{step}\ntip_refinement = true"));
        let off = cfg("cfd", "rans", &format!("{step}\ntip_refinement = false"));
        assert!(unset.aero.cfd.refines_tip_edges() && on.aero.cfd.refines_tip_edges() && !off.aero.cfd.refines_tip_edges());
        assert_eq!(keys(&unset), keys(&on));
        assert_eq!(stamp(&unset), Some(serde_json::json!(true)));
        assert_eq!(stamp(&off), None);
        for c in [&unset, &on, &off] {
            assert!(inputs(c).get("tip_refinement").is_none(), "the raw key is never hashed");
        }
        // `false` is the key of a configuration without the key and without the stamp: today's key, but for MODEL_VERSION.
        let mut without = inputs(&unset);
        without.as_object_mut().unwrap().remove("rans_tip_refinement");
        assert_eq!(without, inputs(&off));
        let (u, f) = (keys(&unset), keys(&off));
        assert!(u.0 != f.0 && u.1 != f.1 && u.2 != f.2);
        // The rebuilt geometry and Euler: no stamp whatever the key says (an explicit `true` is refused there).
        for c in [cfg("cfd", "rans", ""), cfg("cfd", "rans", "tip_refinement = false"), cfg("cfd", "euler", ""), cfg("cfd", "euler", "tip_refinement = false")]
        {
            assert!(stamp(&c).is_none() && !c.aero.cfd.refines_tip_edges());
        }
        assert_eq!(keys(&cfg("cfd", "rans", "")), keys(&cfg("cfd", "rans", "tip_refinement = false")));
        assert_eq!(keys(&cfg("cfd", "euler", "")), keys(&cfg("cfd", "euler", "tip_refinement = false")));
        let examples = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
        for (model, extra, code) in [("euler", "tip_refinement = true", "[IY-C144]"), ("rans", "tip_refinement = true", "[IY-C145]")] {
            let e = Config::from_value(toml::from_str(&cfd_text("cfd", model, extra)).unwrap(), Some(&examples)).unwrap_err().to_string();
            assert!(e.contains(code), "{e}");
        }
        // Barrowman and panel tables do not see the CFD block.
        let (plain, keyed) = (cfg("barrowman", "rans", step), cfg("barrowman", "rans", &format!("{step}\ntip_refinement = false")));
        assert_eq!(keys(&plain), keys(&keyed));
    }

    #[test]
    fn model_version_is_part_of_the_cache_key() {
        // The version constant enters the hashed inputs; this guards against removing it.
        let src = include_str!("main.rs");
        assert!(src.contains("model_version: MODEL_VERSION"));
    }

    #[test]
    fn run_hash_follows_the_configuration_but_not_output_or_resources() {
        let text = include_str!("../../../examples/sample.toml");
        let a = load_sample(text);
        let flight = |c: &Config| run_hash(c, RunKind::Flight);
        let same = load_sample(&text.replace("dir = \"out\"", "dir = \"elsewhere\"").replace("threads = 0 ", "threads = 1 "));
        assert_eq!(flight(&a), flight(&same));
        let windier = load_sample(&text.replace("speed = 4.0 ", "speed = 5.0 "));
        assert_ne!(flight(&a), flight(&windier));
        // Dispersion settings do not make a flight stale, but do make the wind grid stale.
        let other_grid = load_sample(&text.replace("directions = 8", "directions = 12"));
        assert_eq!(flight(&a), flight(&other_grid));
        assert_ne!(run_hash(&a, RunKind::WindGrid), run_hash(&other_grid, RunKind::WindGrid));
        assert_eq!(run_hash(&a, RunKind::MonteCarlo), run_hash(&other_grid, RunKind::MonteCarlo));
    }

    fn unlanded(s: sim::Summary) -> sim::Summary {
        sim::Summary {
            landing_time: f64::NAN,
            landing_east: f64::NAN,
            landing_north: f64::NAN,
            landing_lat: f64::NAN,
            landing_lon: f64::NAN,
            landing_distance: f64::NAN,
            landing_speed: f64::NAN,
            ..s
        }
    }

    #[test]
    fn threshold_values_print_on_the_violated_side() {
        assert_eq!(fmt_vs(1.4977, 1.5, 2), "1.498");
        assert_eq!(fmt_vs(1.2, 1.5, 2), "1.20");
        assert_eq!(fmt_vs(-0.001, 0.0, 2), "-0.001");
        assert_eq!(fmt_vs(15.02, 15.0, 1), "15.02");
        assert_eq!(fmt_vs(14.97, 15.0, 1), "14.97");
        assert_eq!(fmt_vs(50.2, 50.0, 0), "50.2");
        assert_eq!(fmt_vs(1000.4, 1000.0, 0), "1000.4");
        assert_eq!(fmt_vs(0.3329, 1.0 / 3.0, 2), "0.33");
        assert_eq!(fmt_vs(1.5, 1.5, 2), "1.50");
        let cfg = load_sample(include_str!("../../../examples/sample.toml"));
        let ok = sim::Summary { min_stability_cal: 2.0, stability_at_rail_exit: 2.0, apogee: 500.0, rail_exit_speed: 30.0, ..sample_summary() };
        let m = |v: f64| flight_warnings(&cfg, &sim::Summary { min_stability_cal: v, ..ok.clone() }).join("\n");
        assert!(m(1.4977).contains("minimum static margin 1.498 cal") && m(1.4977).contains("is below the recommended 1.5 cal"), "{}", m(1.4977));
        assert!(m(0.9996).contains("minimum static margin 0.9996 cal") && m(0.9996).contains("is below 1.0 cal"), "{}", m(0.9996));
        assert!(m(-0.0004).contains("static margin -0.0004 cal") && m(-0.0004).contains("is negative"), "{}", m(-0.0004));
        let slow = sim::Summary { rail_exit_speed: 14.996, ..ok.clone() };
        let w = flight_warnings(&cfg, &slow).join("\n");
        assert!(w.contains("rail exit speed 14.996 m/s is below 15 m/s"), "{w}");
        let fast = sim::Summary { drogue_deploy_speed: Some(50.3), drogue_deploy_q: Some(1500.0), ..ok };
        assert_eq!(
            deploy_warning("drogue", fast.drogue_deploy_speed, fast.drogue_deploy_q, "recovery.delay").unwrap(),
            "[IY-O518] the drogue opens at 50.3 m/s (q = 1.5 kPa): a canopy is unlikely to survive; the landing point assumes it does - check recovery.delay"
        );
    }

    #[test]
    fn an_ascent_at_unstable_angles_is_warned_and_counted() {
        let cfg = load_sample(include_str!("../../../examples/sample.toml"));
        let ok = sim::Summary { min_stability_cal: 2.0, stability_at_rail_exit: 2.0, apogee: 500.0, rail_exit_speed: 30.0, ..sample_summary() };
        assert!(!flight_warnings(&cfg, &ok).join("\n").contains("IY-O572"));
        let u = sim::flight::UnstableAngle {
            t: 0.61,
            alpha_deg: 34.46,
            mach: 0.06,
            powered: true,
            duration: 4.28,
            min_margin_cal: -1.18,
            min_margin_alpha_deg: 69.93,
        };
        let bad = sim::Summary { unstable_angle: Some(u), ..ok.clone() };
        let w = flight_warnings(&cfg, &bad);
        assert!(
            w.iter().any(|m| m
                == "[IY-O572] the ascent passed angles of attack where the coefficient table is statically unstable: first at t = 0.61 s (34 deg, Mach 0.06, motor burning), 4.28 s in all, static margin at the flown angle down to -1.18 cal at 70 deg; the small-angle static margin does not describe this flight, which depends on the large-angle coefficients (not validated)"),
            "{w:?}"
        );
        // Dispersion: counted per descent mode, written to the JSON only when there are such runs.
        let none = instability([(Descent::Ballistic, Some(&ok)), (Descent::Parachute, Some(&ok))]);
        assert!(instability_json(&none).get("unstable_angle_runs").is_none());
        assert!(!instability_warnings(&none, "samples").join("\n").contains("IY-O573"));
        let some = instability([(Descent::Ballistic, Some(&bad)), (Descent::Ballistic, Some(&ok)), (Descent::Parachute, Some(&ok))]);
        assert_eq!(instability_json(&some)["unstable_angle_runs"], serde_json::json!({ "ballistic": 1 }));
        let w = instability_warnings(&some, "samples").join("\n");
        assert!(
            w.contains("[IY-O573] 1 of 2 samples (ballistic) passed angles of attack on the ascent where the coefficient table is statically unstable"),
            "{w}"
        );
    }

    #[test]
    fn stability_wind_and_landing_warnings() {
        let cfg = load_sample(include_str!("../../../examples/sample.toml"));
        let ok = sim::Summary { min_stability_cal: 2.0, stability_at_rail_exit: 2.0, apogee: 500.0, ..sample_summary() };
        assert!(flight_warnings(&cfg, &ok).is_empty());
        let resonant = sim::Summary { roll_resonance: Some(sim::RollResonance { t: 0.65, mach: 0.155, frequency: 18.0, crossings: 2 }), ..ok.clone() };
        assert_eq!(
            flight_warnings(&cfg, &resonant),
            ["[IY-O510] roll resonance: the roll rate crosses the resonance rate of the pitch oscillation (18.0 rad/s) at t = 0.65 s, Mach 0.15 (2 crossings); the lateral CG offset, thrust misalignment or asymmetric aero moment can amplify the angle of attack there"]
        );
        let marginal = sim::Summary { min_stability_cal: 1.2, ..ok.clone() };
        assert!(flight_warnings(&cfg, &marginal).iter().any(|w| w.contains("1.20 cal") && w.contains("marginal")));
        let unstable = sim::Summary { min_stability_cal: 0.6, ..ok.clone() };
        assert!(flight_warnings(&cfg, &unstable).iter().any(|w| w.contains("low static margin")));
        let forward = sim::Summary { min_stability_cal: -0.4, ..ok.clone() };
        assert!(flight_warnings(&cfg, &forward).iter().any(|w| w.contains("forward of the CG")));
        // The margin at rail exit counts too.
        let rail = sim::Summary { stability_at_rail_exit: 0.9, ..ok.clone() };
        assert!(flight_warnings(&cfg, &rail).iter().any(|w| w.contains("0.90 cal")));
        // The sample wind is a power law: apogees above 1000 m are an extrapolation.
        let high = sim::Summary { apogee: 4440.7, ..ok.clone() };
        let w = flight_warnings(&cfg, &high);
        assert!(w.iter().any(|w| w.contains("extrapolated") && w.contains("wind.ref_height")), "{w:?}");
        let mut constant = cfg.clone();
        constant.wind.model = sim::WindModel::Constant;
        assert!(flight_warnings(&constant, &high).is_empty());
        let w = flight_warnings(&cfg, &unlanded(ok));
        assert!(w.iter().any(|w| w.contains("DID NOT LAND") && w.contains("sim.max_time")), "{w:?}");
    }

    #[test]
    fn implausible_size_and_cg_outside_the_body() {
        let cfg = load_sample(include_str!("../../../examples/sample.toml"));
        assert!(size_warnings(&cfg, 2.0, 0.1).is_empty());
        let w = size_warnings(&cfg, 2000.0, 100.0);
        assert!(w.len() == 2 && w.iter().all(|w| w.contains("stl_scale")), "{w:?}");
        assert!(size_warnings(&cfg, 0.01, 0.1).iter().any(|w| w.contains("length")));
        let mut c = cfg.clone();
        c.rocket.cg_dry = 3.0;
        let e = check_cg(&c, 2.0).unwrap_err().to_string();
        assert!(e.contains("rocket.cg_dry") && e.contains("outside the body"), "{e}");
        assert!(check_cg(&cfg, 2.0).is_ok());
        // The real geometry check accepts the sample and rejects a CG beyond its length.
        let g = geometry(&cfg).unwrap();
        c.rocket.cg_dry = g.length + 0.5;
        assert!(geometry(&c).unwrap_err().to_string().contains("rocket.cg_dry"));
    }

    #[test]
    fn motor_must_lie_inside_the_body() {
        let (mut cfg, _g_cfg) = sample_config("aftx");
        let len = prepare(&cfg).unwrap().table.meta.length;
        assert!(prepare(&cfg).is_ok());
        cfg.motor.aft_x = Some(len);
        assert!(prepare(&cfg).is_ok());
        cfg.motor.aft_x = Some(0.2);
        let e = prepare(&cfg).err().unwrap().to_string();
        assert!(e.contains("motor.aft_x = 0.2 m") && e.contains("outside the body") && e.contains(&format!("{len:.4}")), "{e}");
        cfg.motor.aft_x = Some(10.0);
        assert!(prepare(&cfg).err().unwrap().to_string().contains("motor.aft_x = 10 m"));
    }

    #[test]
    fn unstable_flight_is_not_usable() {
        let reason = |m: f64| stability_reason(&summary_with_margin(m));
        assert!(reason(1.5).is_none() && reason(0.0).is_none());
        let m = reason(-0.234).unwrap();
        assert_eq!(m, "RESULTS NOT USABLE: [IY-O020] the rocket is statically UNSTABLE (min static margin -0.23 cal at t = 1.00 s, Mach 0.30)");
        // without a recorded location the message has none
        let s = sim::Summary { static_margin_min_t: f64::NAN, ..summary_with_margin(-0.234) };
        assert_eq!(stability_reason(&s).unwrap(), "RESULTS NOT USABLE: [IY-O020] the rocket is statically UNSTABLE (min static margin -0.23 cal)");
        let w = flight_warnings(&load_sample(include_str!("../../../examples/sample.toml")), &summary_with_margin(-0.234));
        assert!(w.iter().any(|w| w.starts_with("[IY-O506] static margin -0.23 cal at t = 1.00 s, Mach 0.30 is negative")), "{w:?}");
        let j = stability_json(Some(&summary_with_margin(-0.5)));
        assert_eq!((j["stable"].as_bool(), j["static_margin_min_cal"].as_f64()), (Some(false), Some(-0.5)));
        assert_eq!(stability_json(Some(&summary_with_margin(2.0)))["stable"].as_bool(), Some(true));
        assert!(stability_json(None)["stable"].is_null());
        // end to end: the sample stays usable, a CG far aft does not
        let (mut cfg, _g_cfg) = sample_config("unstable");
        assert!(run_sim(&cfg, Some(Descent::Parachute)).unwrap().is_none());
        cfg.rocket.cg_dry = prepare(&cfg).unwrap().table.meta.length * 0.97;
        let why = run_sim(&cfg, Some(Descent::Parachute)).unwrap().expect("unstable flight must be incomplete");
        assert!(why.starts_with("RESULTS NOT USABLE") && why.contains("UNSTABLE"), "{why}");
        let (_, nominal) = nominal_warnings(&cfg, &prepare(&cfg).unwrap(), &simulation(&cfg, &prepare(&cfg).unwrap()).unwrap());
        assert!(nominal.unwrap().static_margin_min() < 0.0);
    }

    #[test]
    fn parachute_override_needs_enabled_recovery() {
        let (mut cfg, _g_cfg) = sample_config("chute_override");
        assert!(check_descent_override(&cfg, Some(Descent::Parachute)).is_ok());
        cfg.recovery.enabled = false;
        assert_eq!(
            check_descent_override(&cfg, Some(Descent::Parachute)).unwrap_err().to_string(),
            "[IY-O001] --descent parachute needs recovery.enabled = true"
        );
        assert!(check_descent_override(&cfg, Some(Descent::Ballistic)).is_ok() && check_descent_override(&cfg, None).is_ok());
    }

    #[test]
    fn free_flight_margin_without_fast_flight_is_not_a_number() {
        let s = sim::Summary { min_stability_cal: f64::NAN, ..sample_summary() };
        assert_eq!(free_flight_margin_text(&s), "n/a (airspeed < 10 m/s)");
        assert_eq!(free_flight_margin_text(&sim::Summary { min_stability_cal: 1.234, ..sample_summary() }), "1.23 cal");
    }

    #[test]
    fn aero_force_flag_has_help() {
        use clap::CommandFactory;
        let mut cmd = Cli::command();
        assert!(cmd.render_long_help().to_string().contains("aero.calibration=FILE"));
        let aero = cmd.find_subcommand_mut("aero").unwrap();
        let force = aero.get_arguments().find(|a| a.get_id() == "force").unwrap();
        assert!(force.get_help().is_some_and(|h| h.to_string().starts_with("Rebuild the table")));
    }

    #[test]
    fn coarse_aero_grids_warn() {
        let mut cfg = load_sample(include_str!("../../../examples/sample.toml"));
        assert!(grid_warnings(&cfg).is_empty());
        cfg.aero.mach_step = 3.0;
        cfg.aero.alpha_step_deg = 89.0;
        let w = grid_warnings(&cfg);
        assert_eq!(w.len(), 2, "{w:?}");
        assert!(
            w[0].starts_with("[IY-O500] aero.mach_step = 3 is coarse (> 0.1)") && w[1].starts_with("[IY-O501] aero.alpha_step_deg = 89 is coarse (> 5 deg)"),
            "{w:?}"
        );
        // A general Barrowman table is built with general_mach_step.
        cfg.aero.table_kind = aero::table::TableKind::General;
        cfg.aero.general_mach_step = 0.2;
        assert!(grid_warnings(&cfg)[0].starts_with("[IY-O500] aero.general_mach_step = 0.2 is coarse"));
        cfg.aero.general_mach_step = 0.05;
        cfg.aero.alpha_step_deg = 1.0;
        assert!(grid_warnings(&cfg).is_empty());
        // An external table has its own grid.
        cfg.aero.method = config::AeroMethod::Table;
        cfg.aero.alpha_step_deg = 89.0;
        assert!(grid_warnings(&cfg).is_empty());
    }

    #[test]
    fn geometry_outputs_are_listed() {
        let (cfg, _g_cfg) = sample_config("geom_files");
        let files = write_geometry(&cfg, &geometry(&cfg).unwrap()).unwrap();
        let names: Vec<_> = files.iter().map(|f| f.file_name().unwrap().to_string_lossy().into_owned()).collect();
        assert_eq!(names, ["geometry.json", "profile.csv"]);
        assert!(files.iter().all(|f| f.is_file()));
    }

    #[test]
    fn ballistic_descent_beyond_the_table_angles_is_not_usable() {
        // Sample, ballistic, 4 m/s from the east: the descent turns broadside (alpha ~ 90 deg).
        let (mut cfg, _g_cfg) = sample_config("angle_range");
        cfg.wind.speed = 4.0;
        cfg.wind.direction_deg = 90.0;
        cfg.output.kml = false;
        let summary =
            |cfg: &Config| -> serde_json::Value { serde_json::from_str(&std::fs::read_to_string(cfg.out_dir().join("summary.json")).unwrap()).unwrap() };
        // Table up to 90 deg (the default): every lookup inside the table.
        assert_eq!(run_sim(&cfg, Some(Descent::Ballistic)).unwrap(), None);
        let j = summary(&cfg);
        assert_eq!((j["aero_table_range"]["angle_beyond"].as_u64(), j["aero_table_range"]["angles_in_range"].as_bool()), (Some(0), Some(true)));
        // Table up to 30 deg: the descent uses linearly extrapolated coefficients; the run is flagged as not usable
        // whatever landing point they give.
        cfg.aero.alpha_max_deg = 30.0;
        let why = run_sim(&cfg, Some(Descent::Ballistic)).unwrap().expect("lookups beyond the angle range must be reported");
        assert!(
            why.starts_with("RESULTS NOT USABLE: ") && why.contains("lookups beyond the aero table's angle range") && why.contains("> alpha_max 30.0 deg"),
            "{why}"
        );
        assert!(why.ends_with("the descent uses extrapolated coefficients; build the table up to 90 deg"), "{why}");
        let j = summary(&cfg);
        assert_eq!(j["aero_table_range"]["angles_in_range"].as_bool(), Some(false));
        assert!(j["aero_table_range"]["angle_beyond"].as_u64().unwrap() > 0, "{j}");
    }

    #[test]
    fn general_table_unstable_in_yaw_is_not_usable() {
        // The sample's table as a general table, once as it is and once with the yaw centre of
        // pressure moved to 20 % of the length (forward of the CG); pitch is unchanged.
        let (mut cfg, _g_cfg) = sample_config("yaw_unstable");
        let t = prepare(&cfg).unwrap().table;
        let (alphas, betas) = general_axes();
        let g = t.to_general(alphas, betas);
        let (d, x_yaw) = (t.meta.ref_diameter, 0.2 * t.meta.length);
        let bad = AeroTable::general_from_fn(g.meta.clone(), |m, a, b| {
            let mut c = g.lookup6(m, a.to_radians(), b.to_radians());
            c.cn = -x_yaw * c.cy / d;
            c
        });
        std::fs::create_dir_all(&cfg.output.dir).unwrap();
        let (good_path, bad_path) = (cfg.output.dir.join("good_table.csv"), cfg.output.dir.join("bad_table.csv"));
        g.save(&good_path).unwrap();
        bad.save(&bad_path).unwrap();
        cfg.aero.method = config::AeroMethod::Table;
        cfg.aero.table = Some(good_path);
        assert!(run_sim(&cfg, Some(Descent::Ballistic)).unwrap().is_none());
        let j: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(cfg.out_dir().join("summary.json")).unwrap()).unwrap();
        let (pitch, yaw) = (j["static_margin_pitch_min_cal"].as_f64().unwrap(), j["static_margin_yaw_min_cal"].as_f64().unwrap());
        assert!(pitch > 1.0 && (pitch - yaw).abs() < 1e-9 && j["stable"].as_bool() == Some(true), "{pitch} {yaw}");
        cfg.aero.table = Some(bad_path);
        let why = run_sim(&cfg, Some(Descent::Ballistic)).unwrap().expect("a yaw-unstable rocket must be reported");
        assert!(why.starts_with("RESULTS NOT USABLE") && why.contains("UNSTABLE"), "{why}");
        let j: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(cfg.out_dir().join("summary.json")).unwrap()).unwrap();
        assert!(j["static_margin_pitch_min_cal"].as_f64().unwrap() > 1.0 && j["static_margin_yaw_min_cal"].as_f64().unwrap() < 0.0, "{j}");
        assert_eq!(j["stable"].as_bool(), Some(false));
        // The dispersion verdict of the nominal flight as well.
        let p = prepare(&cfg).unwrap();
        let (_, nominal) = nominal_warnings(&cfg, &p, &simulation(&cfg, &p).unwrap());
        let nominal = nominal.unwrap();
        assert!(nominal.static_margin_yaw_min_cal < 0.0 && matches!(nominal.stability(), Stability::Unstable(_)), "{nominal:?}");
    }

    #[test]
    fn broadside_ballistic_falls_are_warned_and_counted() {
        let cfg = load_sample(include_str!("../../../examples/sample.toml"));
        let flat = sample_summary();
        let fell = sim::Summary { broadside_time: 145.5, ..sample_summary() };
        let short = sim::Summary { broadside_time: 9.0, ..sample_summary() };
        let broadside = |s: &sim::Summary| flight_warnings(&cfg, s).into_iter().filter(|w| w.contains("broadside")).collect::<Vec<_>>();
        assert!(broadside(&flat).is_empty() && broadside(&short).is_empty());
        assert_eq!(
            broadside(&fell),
            ["[IY-O509] the ballistic descent fell broadside (angle of attack 60 to 120 deg for 146 s): the landing depends on the large-angle aerodynamics, which are not validated"]
        );
        // the parachute descent is not checked
        assert!(broadside(&sim::Summary { descent: Descent::Parachute, ..fell.clone() }).is_empty());
        let para = sim::Summary { descent: Descent::Parachute, ..sample_summary() };
        let v = instability(vec![
            (Descent::Ballistic, Some(&fell)),
            (Descent::Ballistic, Some(&short)),
            (Descent::Ballistic, None),
            (Descent::Parachute, Some(&para)),
        ]);
        let w = instability_warnings(&v, "wind-grid cases");
        assert_eq!(
            w,
            ["[IY-O536] 1 of 3 ballistic wind-grid cases fell broadside (angle of attack 60 to 120 deg for more than 10 s): the landing depends on the large-angle aerodynamics, which are not validated"]
        );
        // it does not make the results unusable
        assert!(instability_reason(&v, "wind-grid cases", "h").is_none());
        let j = instability_json(&v);
        assert_eq!(j["broadside_runs"], serde_json::json!({ "ballistic": 1 }));
    }

    #[test]
    fn unknown_static_stability_is_not_usable() {
        let why = "at t = 0.50 s: the yaw normal-force slope dCy/dbeta is zero at Mach 0.10";
        let s = sim::Summary { stability_unknown: Some(why.into()), static_margin_yaw_min_cal: f64::NAN, ..sample_summary() };
        assert_eq!(s.stability(), Stability::Unknown(why.into()));
        assert_eq!(stability_reason(&s).unwrap(), format!("RESULTS NOT USABLE: [IY-O021] static stability could not be evaluated ({why})"));
        assert_eq!(stable_flag(&s), None);
        let cfg = load_sample(include_str!("../../../examples/sample.toml"));
        let j = summary_json(&cfg, &s, &[]).unwrap();
        assert!(j["stable"].is_null() && j["static_margin_yaw_min_cal"].is_null() && j["stability_unknown"] == why, "{j}");
        assert!(flight_warnings(&cfg, &s).iter().any(|w| w.starts_with(&format!("[IY-O505] static stability could not be evaluated ({why})"))));
        let n = stability_json(Some(&s));
        assert!(n["stable"].is_null() && n["stability_unknown"] == why && n["static_margin_min_cal"] == 2.0, "{n}");
        // A known negative margin is unstable even when another margin is unknown.
        let both = sim::Summary { stability_at_rail_exit: -0.5, ..s.clone() };
        assert_eq!(both.stability(), Stability::Unstable(-0.5));
        // Counts: unknown runs are counted separately and make the run unusable; failed runs are not counted.
        let ok = summary_with_margin(1.5);
        let v = instability(vec![(Descent::Ballistic, Some(&ok)), (Descent::Ballistic, Some(&s)), (Descent::Ballistic, None), (Descent::Parachute, Some(&ok))]);
        assert_eq!((v[0].total, v[0].unstable, v[0].unknown), (3, 0, 1));
        let j = instability_json(&v);
        assert_eq!((j["stability_unknown_runs"]["ballistic"].as_u64(), j["stability_unknown_runs"]["parachute"].as_u64()), (Some(1), Some(0)));
        assert_eq!(
            instability_reason(&v, "wind-grid cases", "increase the static margin").unwrap(),
            format!("RESULTS NOT USABLE: [IY-O026] 1 of 3 wind-grid cases (ballistic): static stability could not be evaluated (first: {why})")
        );
        assert!(instability_warnings(&v, "wind-grid cases").iter().any(|w| w.contains("static stability could not be evaluated")));
        // Unstable and unknown runs together: both clauses.
        let bad = summary_with_margin(-0.3);
        let v = instability(vec![(Descent::Ballistic, Some(&bad)), (Descent::Ballistic, Some(&s))]);
        let msg = instability_reason(&v, "Monte Carlo samples", "hint").unwrap();
        assert!(
            msg.contains("1 of 2 Monte Carlo samples (ballistic) are statically UNSTABLE")
                && msg.contains("hint; [IY-O026] 1 of 2")
                && msg.contains("could not be evaluated"),
            "{msg}"
        );
    }

    #[test]
    fn general_table_without_side_force_has_unknown_stability() {
        // The sample's table as a general table without any side force: the yaw margin cannot be evaluated.
        let (mut cfg, _g_cfg) = sample_config("yaw_unknown");
        let t = prepare(&cfg).unwrap().table;
        let (alphas, betas) = general_axes();
        let g = t.to_general(alphas, betas);
        let flat = AeroTable::general_from_fn(g.meta.clone(), |m, a, b| {
            let mut c = g.lookup6(m, a.to_radians(), b.to_radians());
            (c.cy, c.cn) = (0.0, 0.0);
            c
        });
        std::fs::create_dir_all(&cfg.output.dir).unwrap();
        let path = cfg.output.dir.join("flat_table.csv");
        flat.save(&path).unwrap();
        cfg.aero.method = config::AeroMethod::Table;
        cfg.aero.table = Some(path);
        let why = run_sim(&cfg, Some(Descent::Ballistic)).unwrap().expect("unknown stability must make the run unusable");
        assert!(
            why.starts_with("RESULTS NOT USABLE: [IY-O021] static stability could not be evaluated (at t = ")
                && why.contains("yaw normal-force slope dCy/dbeta is zero"),
            "{why}"
        );
        let j: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(cfg.out_dir().join("summary.json")).unwrap()).unwrap();
        assert!(j["stable"].is_null() && j["static_margin_yaw_min_cal"].is_null() && j["static_margin_pitch_min_cal"].as_f64().unwrap() > 1.0, "{j}");
        assert!(j["stability_unknown"].as_str().unwrap().contains("dCy/dbeta"));
    }

    #[test]
    fn thrust_line_check_flies_four_tilts_fixed_on_the_rail() {
        let (cfg, _g_cfg) = sample_config("thrust_line");
        let p = prepare(&cfg).unwrap();
        let simu = simulation(&cfg, &p).unwrap();
        let apogee = simu.run(Descent::Ballistic, false).unwrap().summary.apogee;
        let [lo, hi] = thrust_line_check(&simu, apogee, 0.5).unwrap();
        // The cases are the configured flight with a 0.5 deg misalignment at the azimuths 0, 90, 180 and 270 deg.
        let changes: Vec<f64> = [0.0, 90.0, 180.0, 270.0]
            .iter()
            .map(|&az| {
                let mut s = simu.clone();
                s.thrust_line = sim::ThrustLine { misalignment_deg: 0.5, misalignment_azimuth_deg: az, offset: [0.0, 0.0] };
                s.run(Descent::Ballistic, false).unwrap().summary.apogee / apogee - 1.0
            })
            .collect();
        let (min, max) = changes.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &c| (a.min(c), b.max(c)));
        assert!((lo - min).abs() < 1e-9 && (hi - max).abs() < 1e-9, "{lo} {hi} against {changes:?}");
        // The sample leaves the rail at about 46 m/s: a few per cent, below the warning.
        assert!((-0.1..-0.01).contains(&lo) && hi < 0.1, "{lo} {hi}");
        let defaults = config::ThrustLineCheckCfg::default();
        assert!(thrust_line_warning(Some([lo, hi]), &defaults).is_none());
        // The directions are fixed on the rail: rolling the axisymmetric body on the rail changes nothing.
        let mut rolled = simu.clone();
        rolled.launch.roll_deg = 30.0;
        let [rlo, rhi] = thrust_line_check(&rolled, apogee, 0.5).unwrap();
        assert!((rlo - lo).abs() < 1e-6 && (rhi - hi).abs() < 1e-6, "{rlo} {rhi} against {lo} {hi}");
        assert!(thrust_line_check(&simu, f64::NAN, 0.5).is_none() && thrust_line_check(&simu, 0.0, 0.5).is_none());
        // A larger tilt moves the apogee further.
        let [lo2, _] = thrust_line_check(&simu, apogee, 1.0).unwrap();
        assert!(lo2 < lo, "{lo2} against {lo}");
        // End to end: summary.json records the check of the flight.
        assert!(run_sim(&cfg, Some(Descent::Ballistic)).unwrap().is_none());
        let j: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(cfg.out_dir().join("summary.json")).unwrap()).unwrap();
        let c = &j["thrust_line_check"];
        assert_eq!(c["tilt_deg"].as_f64(), Some(0.5));
        assert!((c["apogee_change_min"].as_f64().unwrap() - lo).abs() < 1e-9 && (c["apogee_change_max"].as_f64().unwrap() - hi).abs() < 1e-9, "{c}");
        assert!(!j["warnings"].as_array().unwrap().iter().any(|w| w.as_str().unwrap().starts_with("[IY-O569]")));
    }

    #[test]
    fn thrust_line_check_follows_its_configuration() {
        let (mut cfg, _g_cfg) = sample_config("thrust_line_cfg");
        let p = prepare(&cfg).unwrap();
        let simu = simulation(&cfg, &p).unwrap();
        let apogee = simu.run(Descent::Ballistic, false).unwrap().summary.apogee;
        let read = |cfg: &Config| -> serde_json::Value {
            assert!(run_sim(cfg, Some(Descent::Ballistic)).unwrap().is_none());
            serde_json::from_str(&std::fs::read_to_string(cfg.out_dir().join("summary.json")).unwrap()).unwrap()
        };
        let o569 = |j: &serde_json::Value| j["warnings"].as_array().unwrap().iter().filter(|w| w.as_str().unwrap().starts_with("[IY-O569]")).count();
        // Off: no extra flights, null in summary.json, no warning even with a threshold the flight would cross.
        cfg.sim.thrust_line_check = config::ThrustLineCheckCfg { enabled: false, tilt_deg: 2.0, warn_percent: 0.1 };
        assert!(configured_thrust_line_check(&cfg, &simu, apogee).is_none());
        let j = read(&cfg);
        assert!(j["thrust_line_check"].is_null() && o569(&j) == 0, "{}", j["thrust_line_check"]);
        // On with another tilt and threshold: the record carries the tilt, the warning its tilt and threshold.
        cfg.sim.thrust_line_check = config::ThrustLineCheckCfg { enabled: true, tilt_deg: 2.0, warn_percent: 0.1 };
        let [lo, hi] = configured_thrust_line_check(&cfg, &simu, apogee).unwrap();
        assert_eq!(thrust_line_check(&simu, apogee, 2.0), Some([lo, hi]));
        let j = read(&cfg);
        let c = &j["thrust_line_check"];
        assert_eq!(c["tilt_deg"].as_f64(), Some(2.0));
        assert!((c["apogee_change_min"].as_f64().unwrap() - lo).abs() < 1e-12, "{c}");
        assert_eq!(o569(&j), 1);
        let w = j["warnings"].as_array().unwrap().iter().map(|w| w.as_str().unwrap()).find(|w| w.starts_with("[IY-O569]")).unwrap();
        assert!(w.starts_with("[IY-O569] a thrust-line tilt of 2 deg changes") && w.contains("more than 0.1 %:"), "{w}");
    }

    #[test]
    fn dispersion_warns_when_a_sensitive_flight_draws_no_thrust_misalignment() {
        let (mut cfg, _g_cfg) = sample_config("dispersion_thrust_line");
        let p = prepare(&cfg).unwrap();
        let o571 = |cfg: &Config| -> Vec<String> {
            let base = simulation(cfg, &p).unwrap();
            nominal_warnings(cfg, &p, &base).0.into_iter().filter(|w| w.starts_with("[IY-O571]")).collect()
        };
        // The sample flight is not sensitive (its check stays inside the default 10 %): no warning in either mode.
        cfg.dispersion.mode = sim::DispersionMode::MonteCarlo;
        assert!(o571(&cfg).is_empty());
        cfg.dispersion.mode = sim::DispersionMode::WindGrid;
        assert!(o571(&cfg).is_empty());
        // A threshold the flight crosses: the Monte Carlo without a thrust misalignment and the wind grid are warned about.
        cfg.sim.thrust_line_check = config::ThrustLineCheckCfg { enabled: true, tilt_deg: 0.5, warn_percent: 0.1 };
        cfg.dispersion.mode = sim::DispersionMode::MonteCarlo;
        let w = o571(&cfg);
        assert_eq!(w.len(), 1, "{w:?}");
        assert!(w[0].contains("dispersion.monte_carlo.thrust_misalignment_deg = 0") && w[0].contains("more than 0.1 %"), "{}", w[0]);
        cfg.dispersion.mode = sim::DispersionMode::WindGrid;
        let w = o571(&cfg);
        assert_eq!(w.len(), 1, "{w:?}");
        assert!(w[0].contains("the wind grid flies the nominal rocket"), "{}", w[0]);
        // A Monte Carlo that draws a thrust misalignment is not warned about; nor is anything with the check switched off.
        cfg.dispersion.mode = sim::DispersionMode::MonteCarlo;
        cfg.dispersion.monte_carlo.thrust_misalignment_deg = 1.0;
        assert!(o571(&cfg).is_empty());
        cfg.dispersion.monte_carlo.thrust_misalignment_deg = 0.0;
        cfg.sim.thrust_line_check.enabled = false;
        assert!(o571(&cfg).is_empty());
        cfg.dispersion.mode = sim::DispersionMode::WindGrid;
        assert!(o571(&cfg).is_empty());
    }

    #[test]
    fn dispersion_warns_about_a_slow_rail_exit_without_a_thrust_misalignment() {
        let (mut cfg, _g_cfg) = sample_config("dispersion_slow_rail");
        // The sample leaves a 1 m rail at about 20 m/s; a threshold of the thrust-line check that the flight stays
        // within, so that only the slow rail exit makes it sensitive.
        cfg.launch.rail_length = 1.0;
        cfg.sim.thrust_line_check.warn_percent = 100.0;
        let p = prepare(&cfg).unwrap();
        let o571 = |cfg: &Config| -> Vec<String> {
            let base = simulation(cfg, &p).unwrap();
            nominal_warnings(cfg, &p, &base).0.into_iter().filter(|w| w.starts_with("[IY-O571]")).collect()
        };
        for mode in [sim::DispersionMode::MonteCarlo, sim::DispersionMode::WindGrid] {
            cfg.dispersion.mode = mode;
            let w = o571(&cfg);
            assert_eq!(w.len(), 1, "{w:?}");
            assert!(w[0].contains("the nominal rail exit speed 2") && w[0].contains("m/s is below 25 m/s"), "{}", w[0]);
            assert!(!w[0].contains("thrust-line tilt"), "{}", w[0]);
        }
        // A Monte Carlo that draws a thrust misalignment is not warned about; nor is anything with the check switched off.
        cfg.dispersion.mode = sim::DispersionMode::MonteCarlo;
        cfg.dispersion.monte_carlo.thrust_misalignment_deg = 1.0;
        assert!(o571(&cfg).is_empty());
        cfg.dispersion.monte_carlo.thrust_misalignment_deg = 0.0;
        cfg.sim.thrust_line_check.enabled = false;
        assert!(o571(&cfg).is_empty());
        cfg.dispersion.mode = sim::DispersionMode::WindGrid;
        assert!(o571(&cfg).is_empty());
    }

    #[test]
    fn the_dispersion_thrust_line_warning_names_each_reason_that_holds() {
        let (mut cfg, _g_cfg) = sample_config("dispersion_reasons");
        cfg.dispersion.mode = sim::DispersionMode::MonteCarlo;
        let msg = |range: Option<[f64; 2]>, v: f64| dispersion_thrust_line_message(&cfg, range, v);
        // Neither reason: a check inside 10 % and a fast rail exit, or a failed check and a fast rail exit.
        assert!(msg(Some([-0.05, 0.01]), 30.0).is_none());
        assert!(msg(None, 30.0).is_none());
        // The check alone.
        let w = msg(Some([-0.12, 0.01]), 30.0).unwrap();
        assert!(w.starts_with("[IY-O571] a thrust-line tilt of 0.5 deg changes the nominal apogee by -12.0 to +1.0 %, more than 10 %, but "), "{w}");
        assert!(!w.contains("rail exit speed"), "{w}");
        // The rail exit speed alone, also when the check failed.
        let w = msg(Some([-0.05, 0.01]), 20.0).unwrap();
        assert!(w.starts_with("[IY-O571] the nominal rail exit speed 20.0 m/s is below 25 m/s, but "), "{w}");
        assert!(!w.contains("thrust-line tilt"), "{w}");
        assert_eq!(msg(None, 20.0), Some(w));
        // Both.
        let w = msg(Some([-0.12, 0.01]), 20.0).unwrap();
        assert!(w.contains("more than 10 %, and the nominal rail exit speed 20.0 m/s is below 25 m/s, but "), "{w}");
        // A speed just below the threshold is not printed as the threshold; the threshold itself and speeds that are
        // not a speed do not count.
        assert!(msg(None, 24.99).unwrap().contains("24.99 m/s is below 25 m/s"));
        for v in [25.0, 0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(msg(None, v).is_none(), "{v}");
        }
    }

    /// The sample configuration with `extra` appended, its output in a temporary directory.
    fn sample_config_with(tag: &str, extra: &str) -> (Config, TempDir) {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
        let text = format!("{}\n{extra}\n", include_str!("../../../examples/sample.toml"));
        let mut cfg = Config::from_value(toml::from_str(&text).unwrap(), Some(&dir)).unwrap();
        let td = TempDir::new(&format!("cli_{tag}"));
        cfg.output.dir = td.to_path_buf();
        (cfg, td)
    }

    const RESEARCH: &str = "[research]\n[[research.force]]\ndirection = [0, 0, -1]\nx = 1.4\nthrust_fraction = 0.02\nend = \"burnout\"\n\
                            [[research.moment]]\naxis = [0, 1, 0]\nnewton_meters = 0.5\nstart_offset = 0.1\nend = \"rail_exit\"\nend_offset = 0.4\n\
                            [research.roll]\nrate = [[0, 0], [1, 5]]\ntime_constant = 0.02\n";

    fn summary_of(cfg: &Config) -> serde_json::Value {
        assert!(run_sim(cfg, Some(Descent::Ballistic)).unwrap().is_none(), "exit status unchanged");
        serde_json::from_str(&std::fs::read_to_string(cfg.out_dir().join("summary.json")).unwrap()).unwrap()
    }

    fn codes(j: &serde_json::Value, code: &str) -> usize {
        j["warnings"].as_array().unwrap().iter().filter(|w| w.as_str().unwrap().starts_with(code)).count()
    }

    #[test]
    fn research_mode_flies_the_disturbances_records_them_and_warns() {
        let (plain, _g0) = sample_config("research_plain");
        let (cfg, _g1) = sample_config_with("research_on", RESEARCH);
        let (j0, j1) = (summary_of(&plain), summary_of(&cfg));
        assert!(j0.get("research").is_none() && codes(&j0, "[IY-O570]") == 0);
        assert_eq!(codes(&j1, "[IY-O570]"), 1);
        let w = j1["warnings"].as_array().unwrap().iter().map(|w| w.as_str().unwrap()).find(|w| w.starts_with("[IY-O570]")).unwrap();
        assert_eq!(
            w,
            "[IY-O570] research mode ([research]): 1 force, 1 moment, the roll-rate tracking act on the flight; the results are a study of these disturbances, not a prediction of the configured rocket"
        );
        let e = j1["research"]["entries"].as_array().unwrap();
        let names: Vec<&str> = e.iter().map(|x| x["name"].as_str().unwrap()).collect();
        assert_eq!(names, ["force[0]", "moment[0]", "roll"]);
        let exit = j1["rail_exit_time"].as_f64().unwrap();
        assert!((e[0]["start_time"].as_f64().unwrap() - exit).abs() < 1e-12 && e[0]["impulse"].as_f64().unwrap() > 0.0, "{}", e[0]);
        assert!((e[1]["end_time"].as_f64().unwrap() - (exit + 0.4)).abs() < 1e-12 && e[1]["impulse"].is_null(), "{}", e[1]);
        assert!(e[2]["angular_impulse"].is_null() && (e[2]["end_time"].as_f64().unwrap() - (exit + 1.0)).abs() < 1e-12, "{}", e[2]);
        // The disturbances change the flight and its thrust-line check (the tilted flights carry them too).
        assert_ne!(j0["apogee"], j1["apogee"]);
        assert_ne!(j0["thrust_line_check"], j1["thrust_line_check"]);
        // The dispersion studies carry the warning in their nominal warnings.
        let p = prepare(&cfg).unwrap();
        let base = simulation(&cfg, &p).unwrap();
        assert!(base.research.is_some());
        assert_eq!(nominal_warnings(&cfg, &p, &base).0.iter().filter(|w| w.starts_with("[IY-O570]")).count(), 1);
    }

    #[test]
    fn research_mode_switched_off_changes_no_result() {
        let (plain, _g0) = sample_config("research_none");
        let (off, _g1) = sample_config_with("research_off", &RESEARCH.replace("[research]\n", "[research]\nenabled = false\n"));
        let (j0, j1) = (summary_of(&plain), summary_of(&off));
        assert!(j1.get("research").is_none() && codes(&j1, "[IY-O570]") == 0);
        // The run hash too: results computed without the section stay current when it is added switched off.
        for k in ["apogee", "apogee_time", "landing_east", "landing_north", "max_mach", "rail_exit_time", "thrust_line_check", "config_hash"] {
            assert_eq!(j0[k], j1[k], "{k}");
        }
        let (on, _g2) = sample_config_with("research_on_hash", RESEARCH);
        assert_ne!(run_hash(&on, RunKind::Flight), run_hash(&plain, RunKind::Flight));
        let p = prepare(&off).unwrap();
        assert!(simulation(&off, &p).unwrap().research.is_none());
        // An empty window known before the flight is refused when the configuration is read, one at the burnout when
        // the motor is known.
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
        let bad = |extra: &str| {
            let text = format!("{}\n{extra}\n", include_str!("../../../examples/sample.toml"));
            Config::from_value(toml::from_str(&text).unwrap(), Some(&dir))
        };
        let e = format!("{:#}", bad("[research]\n[[research.force]]\ndirection = [0, 0, 0]\nx = 1\n").unwrap_err());
        assert!(e.contains("IY-C147"), "{e}");
        let late = bad("[research]\n[[research.force]]\ndirection = [0, 1, 0]\nx = 1\nstart = \"burnout\"\nend = 1.0\n").unwrap();
        let e = format!("{:#}", prepare(&late).err().unwrap());
        assert!(e.contains("IY-C149"), "{e}");
    }

    #[test]
    fn thrust_line_warning_above_ten_per_cent() {
        let c = config::ThrustLineCheckCfg::default();
        assert!(thrust_line_warning(None, &c).is_none());
        assert!(thrust_line_warning(Some([-0.099, 0.05]), &c).is_none());
        assert!(thrust_line_warning(Some([-0.02, 0.12]), &c).is_some());
        assert_eq!(
            thrust_line_warning(Some([-0.254, 0.015]), &c).unwrap(),
            "[IY-O569] a thrust-line tilt of 0.5 deg changes the apogee by -25.4 to +1.5 % (pitch up, pitch down and both sides), more than 10 %: the flight is sensitive to the thrust line and to other disturbances near the rail exit, which the simulation does not fly; check the motor mount, raise the rail exit speed or the static margin, or spread dispersion.monte_carlo.thrust_misalignment_deg"
        );
        // Another threshold and tilt appear in the text as given.
        let c = config::ThrustLineCheckCfg { enabled: true, tilt_deg: 1.25, warn_percent: 7.5 };
        assert!(thrust_line_warning(Some([-0.07, 0.01]), &c).is_none());
        let w = thrust_line_warning(Some([-0.08, 0.01]), &c).unwrap();
        assert!(w.starts_with("[IY-O569] a thrust-line tilt of 1.25 deg changes the apogee by -8.0 to +1.0 %") && w.contains("more than 7.5 %:"), "{w}");
        assert!(thrust_line_json(None, 0.5).is_null());
        let j = thrust_line_json(Some([-0.254, 0.015]), 0.5);
        assert_eq!((j["tilt_deg"].as_f64(), j["apogee_change_min"].as_f64(), j["apogee_change_max"].as_f64()), (Some(0.5), Some(-0.254), Some(0.015)));
        assert_eq!(thrust_line_json(Some([-0.1, 0.0]), 2.0)["tilt_deg"].as_f64(), Some(2.0));
    }

    #[test]
    fn dual_deploy_main_above_apogee_warns() {
        let mut cfg = load_sample(include_str!("../../../examples/sample.toml"));
        let ok = sim::Summary { min_stability_cal: 2.0, stability_at_rail_exit: 2.0, apogee: 500.0, ..sample_summary() };
        cfg.recovery.enabled = true;
        cfg.recovery.main_cd_s = Some(8.0);
        cfg.recovery.main_altitude = Some(300.0);
        assert!(!flight_warnings(&cfg, &ok).iter().any(|w| w.contains("main_altitude")));
        cfg.recovery.main_altitude = Some(500.0);
        let w = flight_warnings(&cfg, &ok);
        assert!(
            w.iter().any(|w| w == "[IY-O511] recovery.main_altitude = 500 m is above the apogee (500 m): the main opens together with the drogue"),
            "{w:?}"
        );
    }

    #[test]
    fn rail_exit_wind_warning_scales_a_wind_profile_to_the_reference_speed() {
        let mut cfg = load_sample(include_str!("../../../examples/sample.toml"));
        cfg.wind.model = sim::WindModel::Profile;
        cfg.wind.profile = Some("wind_profile_example.csv".into());
        let wind = sim::Wind::from_config(&cfg.wind_config()).unwrap();
        let h = cfg.launch.rail_length * cfg.launch.elevation_deg.to_radians().sin();
        // Reference speed 5 W: the profile scaled by 5, as the wind-grid case of that speed flies it.
        let reference = 5.0 * wind.speed;
        let u = wind.with_speed_direction(reference, wind.direction_deg).unwrap().at(h);
        let expect = u.x.hypot(u.y);
        let ok = sim::Summary { rail_exit_speed: 20.0, ..summary_with_margin(2.0) };
        let w = rail_exit_warnings_at(&cfg, &ok, Some(reference));
        assert!(w.len() == 1 && w[0].contains(&format!("(wind {expect:.1} m/s at {h:.1} m")), "{w:?}");
        // The nominal flight flies the profile as it is (wind.speed is ignored for profiles).
        cfg.wind.speed = 50.0;
        assert!(rail_exit_warnings(&cfg, &ok).is_empty());
        // Monte Carlo: the reference is the profile mean plus two sigma of the wind-speed perturbation.
        cfg.dispersion.mode = sim::DispersionMode::MonteCarlo;
        cfg.dispersion.monte_carlo.wind_speed = 1.5;
        assert!((reference_wind_speed(&cfg) - (wind.speed + 3.0)).abs() < 1e-12);
    }

    #[test]
    fn rail_exit_warnings_for_speed_and_wind_angle() {
        let mut cfg = load_sample(include_str!("../../../examples/sample.toml"));
        let ok = sim::Summary { min_stability_cal: 2.0, stability_at_rail_exit: 2.0, apogee: 500.0, ..sample_summary() };
        assert!(rail_exit_warnings(&cfg, &ok).is_empty());
        let slow = sim::Summary { rail_exit_speed: 12.0, ..ok.clone() };
        let w = rail_exit_warnings(&cfg, &slow);
        assert!(w.iter().any(|w| w.starts_with("[IY-O515] rail exit speed 12.0 m/s is below 15 m/s")), "{w:?}");
        // 8 m/s of wind at every height against 20 m/s: atan(0.4) = 21.8 deg
        cfg.wind.model = sim::WindModel::Constant;
        cfg.wind.speed = 8.0;
        let w = rail_exit_warnings(&cfg, &ok);
        assert!(w.len() == 1 && w[0].contains("wind angle of attack at rail exit is 21.8 deg") && w[0].contains("above 15 deg"), "{w:?}");
        cfg.wind.speed = 5.0; // 14.0 deg
        assert!(rail_exit_warnings(&cfg, &ok).is_empty());
    }

    #[test]
    fn aero_options_reject_an_invalid_atmosphere() {
        let mut cfg = load_sample(include_str!("../../../examples/sample.toml"));
        assert!(aero_options(&cfg).is_ok());
        cfg.atmosphere.model = sim::env::AtmosphereKind::Constant;
        cfg.atmosphere.density = 0.0;
        let e = aero_options(&cfg).unwrap_err().to_string();
        assert!(e.starts_with("[IY-A003] atmosphere.density must be finite and positive"), "{e}");
    }

    #[test]
    fn summary_json_records_landing_hash_and_warnings() {
        let cfg = load_sample(include_str!("../../../examples/sample.toml"));
        let j = summary_json(&cfg, &sample_summary(), &["w1".to_string()]).unwrap();
        assert_eq!(j["landed"], true);
        assert_eq!(j["warnings"][0], "w1");
        // the loader's warnings come first
        let mut profile = cfg.clone();
        profile.load_warnings = vec!["wind.speed is ignored for wind.model = \"profile\"".into()];
        let j = summary_json(&profile, &sample_summary(), &["w1".to_string()]).unwrap();
        assert_eq!(j["warnings"], serde_json::json!(["wind.speed is ignored for wind.model = \"profile\"", "w1"]));
        assert_eq!(j["config_hash"], run_hash(&cfg, RunKind::Flight));
        assert_eq!(j["earth_model"], "flat");
        let mut ecef = cfg.clone();
        ecef.earth.model = sim::EarthModel::Ecef;
        assert_eq!(summary_json(&ecef, &sample_summary(), &[]).unwrap()["earth_model"], "ecef");
        let j = summary_json(&cfg, &unlanded(sample_summary()), &[]).unwrap();
        assert_eq!(j["landed"], false);
        assert!(j["landing_east"].is_null() && j["max_time"] == cfg.sim.max_time);
    }

    #[test]
    fn aero_range_warning_and_json() {
        let none = aero::table::OutOfRangeStats { lookups: 10, ..Default::default() };
        assert_eq!(aero_range_json(&none)["out_of_range"], false);
        assert!(angle_range_reason(&none, 30.0).is_none());
        let s = aero::table::OutOfRangeStats { lookups: 100, mach_above: 7, angle_beyond: 3, max_mach: 2.5, max_abs_alpha_deg: 31.0, ..Default::default() };
        let w = mach_range_reason(&s, 0.0, 2.0).unwrap();
        assert_eq!(
            w,
            "RESULTS NOT USABLE: [IY-O022] 7 of 100 lookups beyond the aero table's Mach range (max Mach 2.50 > mach_max 2.00): coefficients are held at the edge; build the table up to at least Mach 2.5"
        );
        assert!(mach_range_reason(&none, 0.0, 2.0).is_none());
        let below = aero::table::OutOfRangeStats { lookups: 10, mach_below: 2, ..Default::default() };
        assert!(mach_range_reason(&below, 0.5, 2.0).unwrap().contains("2 of 10 lookups below the aero table's Mach range (first Mach 0.50)"));
        assert_eq!(aero_range_json(&s)["machs_in_range"], false);
        // Angles beyond the table: results not usable (exit status 3), not a warning.
        let r = angle_range_reason(&s, 30.0).unwrap();
        assert_eq!(
            r,
            "RESULTS NOT USABLE: [IY-O024] 3 of 100 lookups beyond the aero table's angle range (max |alpha| 31.0 deg > alpha_max 30.0 deg): the descent uses extrapolated coefficients; build the table up to 90 deg"
        );
        assert!(r.starts_with(NOT_USABLE));
        assert!(mach_range_reason(&aero::table::OutOfRangeStats { mach_above: 0, ..s }, 0.0, 2.0).is_none());
        let wide = aero::table::OutOfRangeStats { max_abs_alpha_deg: 120.0, ..s };
        assert!(angle_range_reason(&wide, 90.0).unwrap().ends_with("build the table up to 180 deg (aero.alpha_max_deg)"));
        let j = aero_range_json(&s);
        assert_eq!((j["mach_above"].as_u64(), j["angle_beyond"].as_u64(), j["out_of_range"].as_bool()), (Some(7), Some(3), Some(true)));
        assert_eq!((j["angles_in_range"].as_bool(), aero_range_json(&none)["angles_in_range"].as_bool()), (Some(false), Some(true)));
    }

    #[test]
    fn failed_geometry_checks_keep_the_geometry_warnings() {
        let e = anyhow::anyhow!("rocket.cg_dry = 1 m is outside the body");
        assert_eq!(with_geometry_warnings(e, &[]).to_string(), "rocket.cg_dry = 1 m is outside the body");
        let e = with_geometry_warnings(anyhow::anyhow!("rocket.cg_dry = 1 m is outside the body"), &["w1".into(), "w2".into()]);
        assert_eq!(e.to_string(), "rocket.cg_dry = 1 m is outside the body\n  geometry warning: w1\n  geometry warning: w2");
        // through geometry(): a mesh with a few open edges and a CG behind the body
        let dir = TempDir::new("geom_warn");
        std::fs::create_dir_all(&dir).unwrap();
        let mesh = geom::sample::SampleRocket::default().mesh();
        geom::stl::write_stl_binary(&dir.join("r.stl"), &mesh[1..]).unwrap();
        let mut cfg = load_sample(include_str!("../../../examples/sample.toml"));
        cfg.rocket.stl = Some(dir.join("r.stl"));
        cfg.rocket.stl_scale = 1.0;
        cfg.rocket.cg_dry = 5.0;
        let e = geometry(&cfg).unwrap_err().to_string();
        assert!(
            e.starts_with("[IY-O006] rocket.cg_dry = 5 m is outside the body")
                && e.contains("\n  geometry warning: [IY-G501] the STL surface has 3 open edges of"),
            "{e}"
        );
    }

    #[test]
    fn geometry_warnings_are_read_back_from_geometry_json() {
        let tmp = TempDir::new("cli_gw");
        std::fs::create_dir_all(&tmp).unwrap();
        let mut cfg = load_sample(include_str!("../../../examples/sample.toml"));
        cfg.output.dir = tmp.to_string_lossy().into_owned().into();
        std::fs::write(tmp.join("geometry.json"), r#"{"warnings":["fins look reversed"]}"#).unwrap();
        assert_eq!(stored_geometry_warnings(&cfg), vec!["fins look reversed".to_string()]);
    }

    #[test]
    fn low_static_margin_is_not_called_unstable() {
        let cfg = load_sample(include_str!("../../../examples/sample.toml"));
        let ok = sim::Summary { min_stability_cal: 2.0, stability_at_rail_exit: 2.0, apogee: 500.0, ..sample_summary() };
        let low = sim::Summary { min_stability_cal: 0.6, ..ok.clone() };
        let w = flight_warnings(&cfg, &low);
        assert!(w.iter().any(|w| w.contains("low static margin")) && !w.iter().any(|w| w.contains("UNSTABLE")), "{w:?}");
        let neg = sim::Summary { min_stability_cal: -0.1, ..ok.clone() };
        assert!(flight_warnings(&cfg, &neg).iter().any(|w| w.contains("UNSTABLE")));
        // summary.json: the smallest margin and a stable flag.
        let j = summary_json(&cfg, &low, &[]).unwrap();
        assert_eq!((j["static_margin_min_cal"].as_f64(), j["stable"].as_bool()), (Some(0.6), Some(true)));
        let j = summary_json(&cfg, &neg, &[]).unwrap();
        assert_eq!((j["static_margin_min_cal"].as_f64(), j["stable"].as_bool()), (Some(-0.1), Some(false)));
        let rail = sim::Summary { stability_at_rail_exit: -0.3, ..ok };
        assert_eq!(summary_json(&cfg, &rail, &[]).unwrap()["stable"].as_bool(), Some(false));
    }

    #[test]
    fn dispersion_warning_when_flights_reach_above_the_profile_top() {
        let mut cfg = load_sample(include_str!("../../../examples/sample.toml"));
        let flights = [((0, 0), 5000.0), ((0, 0), 5000.0), ((1, 0), 6500.0), ((1, 0), 6400.0), ((2, 0), f64::NAN), ((3, 0), 7200.0)];
        // power model: no profile, no warning
        assert!(profile_top_warning(&cfg, "Monte Carlo samples", flights).is_none());
        cfg.wind.model = sim::WindModel::Profile;
        cfg.wind.profile = Some("wind_profile_example.csv".into());
        let (_, top, _) = wind_profile_extent(&cfg).unwrap();
        assert_eq!(
            profile_top_warning(&cfg, "Monte Carlo samples", flights).unwrap(),
            format!("[IY-O522] 2 of 4 Monte Carlo samples reach above the top of the wind profile ({top:.0} m), up to 7200 m: the wind above is held at the top value")
        );
        assert!(profile_top_warning(&cfg, "wind-grid cases", [((0, 0), 100.0)]).is_none());
    }

    #[test]
    fn profile_warning_when_apogee_is_above_the_table_top() {
        let mut cfg = load_sample(include_str!("../../../examples/sample.toml"));
        cfg.wind.model = sim::WindModel::Profile;
        cfg.wind.profile = Some("wind_profile_example.csv".into());
        let base = sim::Summary { min_stability_cal: 2.0, stability_at_rail_exit: 2.0, wind_speed: 4.0, ..sample_summary() };
        let low = sim::Summary { apogee: 4440.7, ..base.clone() };
        assert!(flight_warnings(&cfg, &low).is_empty());
        let high = sim::Summary { apogee: 7000.0, ..base };
        let w = flight_warnings(&cfg, &high);
        assert_eq!(
            w,
            vec!["[IY-O512] apogee 7000 m is above the top of the wind profile (6000 m): the wind above 6000 m is held at the top value".to_string()]
        );
        // the extrapolation warning is gated on the effective speed of the table, not on wind.speed
        cfg.wind.model = sim::WindModel::Power;
        cfg.wind.speed = 0.0;
        assert!(flight_warnings(&cfg, &high).is_empty());
        assert_eq!(strip_bom("\u{feff}a"), "a");
    }

    #[test]
    fn profile_warning_when_the_table_starts_above_the_ground() {
        let mut cfg = load_sample(include_str!("../../../examples/sample.toml"));
        let dir = TempDir::new("wprof");
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("w.csv"), "altitude_m,speed,direction_deg\n150,3,270\n6000,10,270\n").unwrap();
        cfg.wind.model = sim::WindModel::Profile;
        cfg.wind.profile = Some(dir.join("w.csv"));
        let s = sim::Summary { min_stability_cal: 2.0, stability_at_rail_exit: 2.0, apogee: 500.0, ..sample_summary() };
        let w = flight_warnings(&cfg, &s);
        assert_eq!(w, vec!["[IY-O513] the wind profile starts at 150 m: the wind below is held at the lowest row".to_string()]);
    }

    #[test]
    fn wind_scale_warning_texts() {
        let mut cfg = load_sample(include_str!("../../../examples/sample.toml"));
        let dir = TempDir::new("wscale");
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("w.csv"), "altitude_m,speed,direction_deg\n0,1,270\n6000,5,270\n").unwrap();
        cfg.wind.model = sim::WindModel::Profile;
        cfg.wind.profile = Some(dir.join("w.csv"));
        let run = |k: f64, v: f64| sim::Summary { wind_scale: Some(k), wind_speed: v, ..sample_summary() };
        // within 1/3 .. 3: no warning; non-profile runs have no scale
        assert!(wind_scale_warning(
            &cfg,
            "wind grid",
            [&run(1.0, 3.0), &run(2.9, 8.7), &run(0.4, 1.2), &sim::Summary { wind_scale: None, ..sample_summary() }]
        )
        .is_none());
        // calm case (v = 0, k = 0) is not a warning
        assert!(wind_scale_warning(&cfg, "wind grid", [&run(0.0, 0.0)]).is_none());
        // the largest deviation is named, with the winds aloft (largest row 5 m/s x k)
        let w = wind_scale_warning(&cfg, "wind grid", [&run(4.5, 9.0), &run(2.0, 4.0), &run(3.5, 7.0)]).unwrap();
        assert_eq!(w, "[IY-O521] wind profile scaled by a factor of 4.5 (wind grid 9.0 m/s vs profile mean 2.0 m/s): winds aloft up to 22 m/s");
        // just above the limit: enough decimals to show it
        let w = wind_scale_warning(&cfg, "wind grid", [&run(3.014, 9.042)]).unwrap();
        assert!(w.starts_with("[IY-O521] wind profile scaled by a factor of 3.01 ("), "{w}");
        let w = wind_scale_warning(&cfg, "wind grid", [&run(3.0004, 9.0)]).unwrap();
        assert!(w.starts_with("[IY-O521] wind profile scaled by a factor of 3.0004 ("), "{w}");
        let w = wind_scale_warning(&cfg, "Monte Carlo sample", [&run(0.1, 0.3)]).unwrap();
        assert!(w.starts_with("[IY-O521] wind profile scaled by a factor of 0.10 (Monte Carlo sample 0.3 m/s vs profile mean 3.0 m/s)"), "{w}");
    }

    #[test]
    fn parachute_warnings_texts() {
        let mut cfg = load_sample(include_str!("../../../examples/sample.toml"));
        cfg.recovery.enabled = true;
        cfg.recovery.delay = 5000.0;
        let base = sim::Summary { descent: Descent::Parachute, landing_time: 100.0, landing_east: 1.0, landing_north: 1.0, ..sample_summary() };
        let never = sim::Summary { drogue_deploy_time: None, landing_speed: 178.0, ..base.clone() };
        let w = parachute_warnings(&cfg, &never);
        assert_eq!(w, vec!["[IY-O519] parachute descent landed at 178 m/s: the parachute did not deploy before landing (recovery.delay = 5000 s)".to_string()]);
        let fast = sim::Summary { drogue_deploy_time: Some(10.0), landing_speed: 22.04, ..base.clone() };
        assert_eq!(
            parachute_warnings(&cfg, &fast),
            vec!["[IY-O520] parachute descent landed at 22.0 m/s, which is above 15 m/s: check recovery.cd_s".to_string()]
        );
        let ok =
            sim::Summary { drogue_deploy_time: Some(10.0), drogue_deploy_speed: Some(20.0), drogue_deploy_q: Some(200.0), landing_speed: 6.0, ..base.clone() };
        assert!(parachute_warnings(&cfg, &ok).is_empty());
        // A deployment at high speed or dynamic pressure (also when the run did not land).
        let hard = sim::Summary { drogue_deploy_speed: Some(129.0), drogue_deploy_q: Some(7200.0), ..ok.clone() };
        let want =
            "[IY-O518] the parachute opens at 129 m/s (q = 7.2 kPa): a canopy is unlikely to survive; the landing point assumes it does - check recovery.delay";
        assert_eq!(parachute_warnings(&cfg, &hard), vec![want.to_string()]);
        assert_eq!(parachute_warnings(&cfg, &unlanded(hard.clone())), vec![want.to_string()]);
        let thin_air = sim::Summary { drogue_deploy_speed: Some(45.0), drogue_deploy_q: Some(2100.0), ..ok.clone() };
        assert_eq!(parachute_warnings(&cfg, &thin_air).len(), 1);
        // Dual deploy: drogue and main are named, each with the setting that decides its opening.
        cfg.recovery.main_cd_s = Some(3.0);
        cfg.recovery.main_altitude = Some(300.0);
        let main = sim::Summary { main_deploy_speed: Some(60.0), main_deploy_q: Some(2300.0), ..hard.clone() };
        assert_eq!(
            parachute_warnings(&cfg, &main),
            vec![
                want.replace("the parachute", "the drogue"),
                "[IY-O518] the main opens at 60 m/s (q = 2.3 kPa): a canopy is unlikely to survive; the landing point assumes it does - check recovery.main_altitude"
                    .to_string()
            ]
        );
        cfg.recovery.main_cd_s = None;
        cfg.recovery.main_altitude = None;
        // A deployment delayed to burnout.
        let delayed =
            sim::Summary { drogue_deploy_time: Some(12.5), deploy_delayed: Some(sim::flight::DeployDelay { nominal_time: 11.25, thrust: 42.0 }), ..ok.clone() };
        assert_eq!(
            parachute_warnings(&cfg, &delayed),
            vec!["[IY-O517] the motor still burns at apogee + recovery.delay (t = 11.25 s, thrust 42.0 N): the parachute deployment is delayed to burnout at 12.50 s"
                .to_string()]
        );
        // ballistic runs and disabled recovery are not judged, unlanded runs only for the deployment
        assert!(parachute_warnings(&cfg, &sim::Summary { descent: Descent::Ballistic, ..never.clone() }).is_empty());
        assert!(parachute_warnings(&cfg, &unlanded(never.clone())).is_empty());
        cfg.recovery.enabled = false;
        assert!(parachute_warnings(&cfg, &hard).is_empty());
        assert!(parachute_warnings(&cfg, &never).is_empty());
    }

    #[test]
    fn min_static_margin_includes_the_rail_exit_value() {
        let s = sim::Summary { min_stability_cal: 2.0, stability_at_rail_exit: 1.1, ..sample_summary() };
        assert_eq!(static_margin_min(&s), 1.1);
        let panel = view::flight_panel(&s, Descent::Ballistic, false);
        let text = console::strip_ansi_codes(&ui().render_panel(&panel).join("\n")).to_string();
        assert!(text.contains("min margin") && text.contains("min margin     1.10 cal"), "{text}");
    }

    #[test]
    fn wind_extrapolation_warning_needs_wind() {
        let mut cfg = load_sample(include_str!("../../../examples/sample.toml"));
        let high = sim::Summary { min_stability_cal: 2.0, stability_at_rail_exit: 2.0, apogee: 4440.7, ..sample_summary() };
        assert!(!flight_warnings(&cfg, &high).is_empty());
        assert!(flight_warnings_at(&cfg, &high, Some(0.0)).is_empty());
        cfg.wind.speed = 0.0;
        assert!(flight_warnings(&cfg, &high).is_empty());
    }

    #[test]
    fn missing_input_files_name_the_path() {
        let mut cfg = load_sample(include_str!("../../../examples/sample.toml"));
        cfg.rocket.stl = Some("no_such_rocket.stl".into());
        for e in [source_hash(&cfg).unwrap_err(), geometry(&cfg).unwrap_err()] {
            assert!(format!("{e:#}").contains("cannot read STL") && format!("{e:#}").contains("no_such_rocket.stl"), "{e:#}");
        }
        let mut cfg = load_sample(include_str!("../../../examples/sample.toml"));
        cfg.motor.eng = "no_such_motor.eng".into();
        assert!(format!("{:#}", load_motor(&cfg).unwrap_err()).contains("no_such_motor.eng"));
        let (mut cfg, _g_cfg) = sample_config("wprof");
        let p = prepare(&cfg).unwrap();
        cfg.wind.model = sim::WindModel::Profile;
        cfg.wind.profile = Some("no_such_wind.csv".into());
        let e = simulation(&cfg, &p).err().expect("missing wind profile accepted");
        assert!(format!("{e:#}").contains("no_such_wind.csv"), "{e:#}");
    }

    #[test]
    fn implausible_body_length_stops_with_a_unit_hint() {
        let (mut cfg, _g_cfg) = sample_config("size");
        cfg.rocket.stl_scale = 1000.0;
        let e = format!("{:#}", geometry(&cfg).unwrap_err());
        assert!(e.contains("body length") && e.contains("rocket.stl_scale") && e.contains("0.1-20 m"), "{e}");
        cfg.rocket.stl_scale = 1e-6;
        assert!(geometry(&cfg).is_err());
    }

    #[test]
    fn cache_key_includes_the_extracted_geometry() {
        let src = include_str!("main.rs");
        let body = &src[src.find("fn source_hash").unwrap()..];
        let body = &body[..body.find("let inputs = Inputs").unwrap()];
        assert!(body.contains("geometry(cfg)"), "source_hash must hash the extracted geometry");
        // Same STL bytes, different extraction input: different key.
        let (cfg, _g_cfg) = sample_config("key");
        let mut other = cfg.clone();
        other.aero.n_slices += 10;
        assert_ne!(source_hash(&cfg).unwrap(), source_hash(&other).unwrap());
    }

    #[test]
    fn cache_key_does_not_see_the_last_digits_of_the_extracted_geometry() {
        // The two values of a geometry that two machines extracted from the same CAD file (they differ in the last digit).
        let a = serde_json::json!({"fins": {"span": 0.013720494176200252, "chord": [0.2, 0.1]}, "n": 12, "name": "x", "length": 2.0});
        let b = serde_json::json!({"fins": {"span": 0.01372049417620025, "chord": [0.2, 0.1]}, "n": 12, "name": "x", "length": 2.0});
        assert_ne!(serde_json::to_vec(&a).unwrap(), serde_json::to_vec(&b).unwrap());
        assert_eq!(geometry_key_bytes(&a).unwrap(), geometry_key_bytes(&b).unwrap());
        // A change in the 11th significant digit or an integer, a string or the structure still changes the key.
        let c = serde_json::json!({"fins": {"span": 0.01372049417, "chord": [0.2, 0.1]}, "n": 12, "name": "x", "length": 2.0});
        let d = serde_json::json!({"fins": {"span": 0.013720494176200252, "chord": [0.2, 0.1]}, "n": 13, "name": "x", "length": 2.0});
        let e = serde_json::json!({"fins": {"span": 0.013720494176200252, "chord": [0.2, 0.1, 0.0]}, "n": 12, "name": "x", "length": 2.0});
        let f = serde_json::json!({"fins": {"span": 0.0137204941762, "chord": [0.2, 0.1]}, "n": 12, "name": "x", "length": 2.0});
        assert_ne!(geometry_key_bytes(&a).unwrap(), geometry_key_bytes(&c).unwrap());
        assert_ne!(geometry_key_bytes(&a).unwrap(), geometry_key_bytes(&d).unwrap());
        assert_ne!(geometry_key_bytes(&a).unwrap(), geometry_key_bytes(&e).unwrap());
        // 12 significant digits: a value that is already rounded to 12 digits is the same as its unrounded neighbours.
        assert_eq!(geometry_key_bytes(&a).unwrap(), geometry_key_bytes(&f).unwrap());
        // The rounding is a fixed point, and whole numbers stay numbers.
        let mut v = a.clone();
        cfd::case::round_floats(&mut v, cfd::case::HASH_DIGITS);
        let mut w = v.clone();
        cfd::case::round_floats(&mut w, cfd::case::HASH_DIGITS);
        assert_eq!(v, w);
        assert_eq!(v["length"].as_f64(), Some(2.0));
        assert_eq!(v["n"].as_i64(), Some(12));
    }

    #[test]
    fn unlanded_flight_replaces_a_stale_kml_without_the_flight() {
        let (mut cfg, _g_cfg) = sample_config("kml");
        cfg.output.kml = true;
        let dir = cfg.out_dir();
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("ignisyeet.kml");
        std::fs::write(&path, "STALE_FLIGHT_MARKER").unwrap();
        write_kml(&cfg, kml::Parts::default(), true).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(!text.contains("STALE_FLIGHT_MARKER") && text.contains("Launch site") && !text.contains("<name>Flight</name>"), "{text}");
    }

    #[test]
    fn html_report_is_written_only_when_output_html_is_set() {
        let (mut cfg, _g_cfg) = sample_config("auto_report");
        cfg.output.kml = false;
        let report = cfg.out_dir().join("report.html");
        let config_path = Path::new("sample.toml");
        assert_eq!(run_sim(&cfg, Some(Descent::Ballistic)).unwrap(), None);
        write_auto_report(&cfg, config_path);
        assert!(!report.exists());
        cfg.output.html = true;
        write_auto_report(&cfg, config_path);
        assert!(std::fs::metadata(&report).unwrap().len() > 0);
    }

    #[test]
    fn unwritable_auto_report_is_an_error_of_run_report_not_a_panic() {
        let (mut cfg, _g_cfg) = sample_config("auto_report_fail");
        cfg.output.kml = false;
        cfg.output.html = true;
        assert_eq!(run_sim(&cfg, Some(Descent::Ballistic)).unwrap(), None);
        // report.html is a directory: the report cannot be written; the caller prints IY-O546 and goes on.
        std::fs::create_dir_all(cfg.out_dir().join("report.html")).unwrap();
        assert!(run_report(&cfg, Path::new("sample.toml"), None, true, true).is_err());
        write_auto_report(&cfg, Path::new("sample.toml"));
    }

    #[test]
    fn failed_sim_removes_the_previous_flight_from_the_kml() {
        let (mut cfg, _g_cfg) = sample_config("failed_kml");
        cfg.output.kml = true;
        // A flight that lands: the KML holds its Flight folder.
        assert_eq!(run_sim(&cfg, Some(Descent::Ballistic)).unwrap(), None);
        let path = cfg.out_dir().join(KML_FILE);
        assert!(std::fs::read_to_string(&path).unwrap().contains("<Folder><name>Flight</name>"));
        // The next run fails (missing motor file): summary.json is the failure marker and the KML has no flight.
        cfg.motor.eng = "no_such_motor.eng".into();
        let e = run_sim(&cfg, Some(Descent::Ballistic)).unwrap_err();
        sim_failed(&cfg, &e);
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.contains("Launch site") && !text.contains("<Folder><name>Flight</name>"), "{text}");
        let j: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(cfg.out_dir().join("summary.json")).unwrap()).unwrap();
        assert_eq!(j["failed"].as_bool(), Some(true));
    }

    #[test]
    fn a_dispersion_run_removes_the_earlier_results_of_its_mode() {
        let (mut cfg, _g_cfg) = sample_config("stale_disp");
        let dir = cfg.out_dir();
        std::fs::create_dir_all(&dir).unwrap();
        let all = ["dispersion.csv", "dispersion_meta.json", "dispersion_mc.csv", "dispersion_summary.json", "summary.json"];
        let fill = || all.iter().for_each(|n| std::fs::write(dir.join(n), "x").unwrap());
        let left = || all.iter().filter(|n| dir.join(n).exists()).copied().collect::<Vec<_>>();
        fill();
        cfg.dispersion.mode = sim::DispersionMode::WindGrid;
        remove_stale_dispersion_outputs(&cfg);
        assert_eq!(left(), ["dispersion_mc.csv", "dispersion_summary.json", "summary.json"]);
        fill();
        cfg.dispersion.mode = sim::DispersionMode::MonteCarlo;
        remove_stale_dispersion_outputs(&cfg);
        assert_eq!(left(), ["dispersion.csv", "dispersion_meta.json", "summary.json"]);
    }

    #[test]
    fn wind_grid_line_marks_failures() {
        assert_eq!(wind_grid_line(Descent::Ballistic, &[10.0, 30.0], 2), "Ballistic: max landing distance 30.0 m");
        let l = wind_grid_line(Descent::Ballistic, &[10.0, 30.0], 3);
        assert!(l.contains("\u{2265} 30.0 m") && l.contains("1 of 3"), "{l}");
        let l = wind_grid_line(Descent::Parachute, &[], 4);
        assert!(l.contains("NO CASE LANDED") && !l.contains("0.0 m"), "{l}");
    }

    #[test]
    fn sample_flight_lands_and_warns_about_the_extrapolated_wind() {
        let (cfg, _g_cfg) = sample_config("warn");
        let p = prepare(&cfg).unwrap();
        let (r, _) = fly_sample(&cfg, &p, Descent::Parachute);
        assert!(r.summary.landed());
        let w = flight_warnings(&cfg, &r.summary);
        assert_eq!(w.len(), 1, "{w:?}");
        assert!(w[0].contains("extrapolated"));
    }

    /// examples/sample.toml (barrowman aero), output in a private temp directory.
    fn sample_config(tag: &str) -> (Config, TempDir) {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
        let mut cfg = Config::from_value(toml::from_str(include_str!("../../../examples/sample.toml")).unwrap(), Some(&dir)).unwrap();
        let td = TempDir::new(&format!("cli_{tag}"));
        cfg.output.dir = td.to_path_buf();
        (cfg, td)
    }

    fn fly_sample(cfg: &Config, p: &Prepared, descent: Descent) -> (sim::SimResult, std::time::Duration) {
        let t0 = std::time::Instant::now();
        let r = simulation(cfg, p).unwrap().run(descent, false).unwrap();
        (r, t0.elapsed())
    }

    #[test]
    fn calibration_consumers_use_overlay_without_changing_cached_table() {
        let (mut cfg, td) = sample_config("calibration_consumers");
        let raw = aero_table(&cfg, false).unwrap();
        let hash = source_hash(&cfg).unwrap();
        let run = run_hash(&cfg, RunKind::Flight);
        let csv = std::fs::read(td.join("aero_table.csv")).unwrap();
        let file = td.join("calibration.csv");
        std::fs::write(&file, "# scope: test rocket\nmach,cn_factor,ca_factor,xcp_shift,source\n0.5,1.1,1.2,0,test\n1.5,1.1,1.2,0,test\n").unwrap();
        cfg.aero.calibration = Some(file.clone());
        assert_eq!(source_hash(&cfg).unwrap(), hash);
        assert_ne!(run_hash(&cfg, RunKind::Flight), run);
        let calibrated = aero_table(&cfg, false).unwrap();
        assert_eq!(calibrated.probe(1.0, 0.1).cn, raw.probe(1.0, 0.1).cn * 1.1);
        assert_eq!(std::fs::read(td.join("aero_table.csv")).unwrap(), csv);
        assert!(aero_table_for(&cfg, false, Sub::Aero).unwrap().calibration().is_none());
        cfg.sim.max_time = 2.0;
        run_sim(&cfg, None).unwrap();
        let summary: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(td.join("summary.json")).unwrap()).unwrap();
        assert_eq!(summary["aero_calibration"]["scope"], "test rocket");
        assert!(summary["warnings"].as_array().unwrap().iter().any(|w| w.as_str().unwrap().contains("IY-O564")));
        cfg.dispersion.mode = sim::DispersionMode::MonteCarlo;
        cfg.dispersion.monte_carlo.samples = 2;
        run_dispersion(&cfg).unwrap();
        let summary: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(td.join("dispersion_summary.json")).unwrap()).unwrap();
        assert!(summary["aero_calibration"]["lookups_below"].as_u64().unwrap() > 0);
        assert!(summary["warnings"].as_array().unwrap().iter().any(|w| w.as_str().unwrap().contains("IY-O565")));
        std::fs::write(&file, "mach,cn_factor,ca_factor,xcp_shift,source\n0.5,1.2,1.2,0,test\n").unwrap();
        assert_ne!(run_hash(&cfg, RunKind::Flight), run);
        cfg.aero.calibration = None;
        run_sim(&cfg, None).unwrap();
        let summary: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(td.join("summary.json")).unwrap()).unwrap();
        assert!(summary.get("aero_calibration").is_none());
    }

    #[test]
    fn sample_default_results_are_unchanged() {
        let (cfg, _g_cfg) = sample_config("default");
        let p = prepare(&cfg).unwrap();
        let (r, _) = fly_sample(&cfg, &p, Descent::Parachute);
        let s = &r.summary;
        assert!((s.apogee - 4440.48).abs() < 0.05 && (s.apogee_time - 26.10).abs() < 0.005, "{} at {}", s.apogee, s.apogee_time);
        assert!((s.landing_east + 655.57).abs() < 0.05 && (s.landing_north + 7707.70).abs() < 0.05, "{} {}", s.landing_east, s.landing_north);
    }

    #[test]
    fn quasi_steady_switch_flies_without_the_rate_and_acceleration_terms() {
        let (mut cfg, _g_cfg) = sample_config("quasi");
        cfg.sim.quasi_steady = true;
        let p = prepare(&cfg).unwrap();
        let sim = simulation(&cfg, &p).unwrap();
        assert_eq!(sim.aero_scale, sim::AeroScale::quasi_steady());
        let s = sim.run(Descent::Parachute, false).unwrap().summary;
        // The flight of the quasi-steady model (static coefficients, damping moment, roll terms).
        assert!((s.apogee - 4440.71).abs() < 0.05 && (s.landing_east + 654.73).abs() < 0.05 && (s.landing_north + 7708.12).abs() < 0.05, "{s:?}");
    }

    #[test]
    fn general_table_sample_matches_axisymmetric_apogee() {
        let (mut cfg, _g_cfg) = sample_config("general");
        cfg.aero.table_kind = aero::table::TableKind::General;
        let p = prepare(&cfg).unwrap();
        assert_eq!(p.table.kind(), aero::table::TableKind::General);
        let (r, _) = fly_sample(&cfg, &p, Descent::Parachute);
        assert!((r.summary.apogee - 4440.48).abs() < 0.5, "apogee {}", r.summary.apogee);
    }

    /// `rocket.fin_override.te_thickness` sets the width of the trailing-edge face; unset keeps the extracted one, also
    /// when other fields are overridden. The width is part of the geometry the table is built for (cache key, `CX0`).
    #[test]
    fn fin_override_te_thickness_sets_the_trailing_edge_width_and_unset_keeps_the_extracted_one() {
        let (mut cfg, _g_cfg) = sample_config("te_override");
        let extracted = geometry(&cfg).unwrap().fins.unwrap();
        let te = extracted.te_thickness.expect("measured on the sample STL");
        assert!((te - extracted.thickness).abs() < 1e-5 * te, "plate fin: te {te} thickness {}", extracted.thickness);
        let key = source_hash(&cfg).unwrap();
        // Another thickness alone leaves the trailing-edge width as extracted.
        cfg.rocket.fin_override = Some(config::FinOverride { thickness: Some(0.003), ..Default::default() });
        let f = geometry(&cfg).unwrap().fins.unwrap();
        assert_eq!((f.thickness, f.te_thickness, f.trailing_edge_thickness()), (0.003, Some(te), te));
        // The width alone leaves the thickness as extracted.
        cfg.rocket.fin_override = Some(config::FinOverride { te_thickness: Some(0.0025), ..Default::default() });
        let f = geometry(&cfg).unwrap().fins.unwrap();
        assert_eq!((f.te_thickness, f.trailing_edge_thickness(), f.thickness), (Some(0.0025), 0.0025, extracted.thickness));
        assert_ne!(source_hash(&cfg).unwrap(), key);
        // A negative width is refused like the other fin lengths.
        let text = include_str!("../../../examples/sample.toml").replacen("[launch]", "[rocket.fin_override]\nte_thickness = -0.001\n\n[launch]", 1);
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
        let e = Config::from_value(toml::from_str(&text).unwrap(), Some(&dir)).unwrap_err().to_string();
        assert!(e.contains("rocket.fin_override.te_thickness"), "{e}");
    }

    /// A fin set without `te_thickness` (the `geometry.json` of an older version, or a fin set that was not extracted)
    /// reads as the thickness, and one without the field does not write it.
    #[test]
    fn a_fin_set_without_the_trailing_edge_width_reads_as_the_thickness() {
        let old = r#"{"count":4,"root_chord":0.03,"tip_chord":0.03,"span":0.03,"sweep":0.0,"thickness":0.00135,"x_le_root":0.27,"body_radius":0.015}"#;
        let f: geom::FinSet = serde_json::from_str(old).unwrap();
        assert_eq!((f.te_thickness, f.trailing_edge_thickness(), f.cant_deg), (None, 0.00135, 0.0));
        assert!(!serde_json::to_string(&f).unwrap().contains("te_thickness"));
        let g = geom::FinSet { te_thickness: Some(0.0024), ..f };
        assert_eq!(g.trailing_edge_thickness(), 0.0024);
        let back: geom::FinSet = serde_json::from_str(&serde_json::to_string(&g).unwrap()).unwrap();
        assert_eq!(back.te_thickness, Some(0.0024));
    }

    #[test]
    fn fin_cant_rolls_the_sample_and_reaches_the_geometry() {
        let (mut cfg, _g_cfg) = sample_config("cant");
        cfg.rocket.fin_cant_deg = 1.0;
        assert_eq!(geometry(&cfg).unwrap().fins.unwrap().cant_deg, 1.0);
        let p = prepare(&cfg).unwrap();
        assert_eq!(p.table.meta.fin_cant_ref_deg, 1.0);
        let sim = simulation(&cfg, &p).unwrap();
        assert_eq!(sim.fin_cant_deg, 1.0);
        let r = sim.run(Descent::Ballistic, true).unwrap();
        let p_max = r.samples.iter().map(|s| s.roll_rate).fold(0.0f64, f64::max);
        assert!(p_max > 1.0, "max roll rate {p_max}");
    }

    /// Prints the integrator comparison table (run with `--ignored --nocapture`).
    #[test]
    #[ignore]
    fn integrator_matrix_report() {
        use sim::{AttitudeKind as A, IntegratorKind as I};
        let (mut cfg, _g_cfg) = sample_config("matrix");
        let p = prepare(&cfg).unwrap();
        for wind in [4.0, 0.0] {
            println!("wind {wind} m/s");
            cfg.wind.speed = wind;
            cfg.sim.integrator = I::Rk4;
            cfg.sim.attitude = A::Normalize;
            cfg.sim.dt = 0.0005;
            let refs: Vec<_> = [Descent::Parachute, Descent::Ballistic].iter().map(|&d| fly_sample(&cfg, &p, d)).collect();
            cfg.sim.dt = 0.002;
            println!(
                "reference rk4 dt=0.5ms: parachute apogee {:.3} land ({:.2}, {:.2}); ballistic apogee {:.3} land ({:.2}, {:.2})",
                refs[0].0.summary.apogee,
                refs[0].0.summary.landing_east,
                refs[0].0.summary.landing_north,
                refs[1].0.summary.apogee,
                refs[1].0.summary.landing_east,
                refs[1].0.summary.landing_north
            );
            for (rtol, atol) in [(1e-7, 1e-6), (1e-9, 1e-9), (1e-10, 1e-10)] {
                cfg.sim.rtol = rtol;
                cfg.sim.atol = atol;
                for i in [I::Rk4, I::Rk45, I::Dop853] {
                    if i == I::Rk4 && rtol != 1e-7 {
                        continue;
                    }
                    for a in [A::Normalize, A::LieGroup] {
                        cfg.sim.integrator = i;
                        cfg.sim.attitude = a;
                        for (k, d) in [Descent::Parachute, Descent::Ballistic].into_iter().enumerate() {
                            match simulation(&cfg, &p).unwrap().run(d, false) {
                                Ok(r) => {
                                    let t0 = std::time::Instant::now();
                                    let _ = simulation(&cfg, &p).unwrap().run(d, false);
                                    let wall = t0.elapsed();
                                    let (s, rf) = (&r.summary, &refs[k].0.summary);
                                    println!("tol {rtol:e}/{atol:e} {i:?}/{a:?} {d:?}: apogee {:.3} ({:+.3}) land E {:.2} N {:.2} (d {:.3}) evals {} wall {:.1} ms qerr {:.1e}", s.apogee, s.apogee - rf.apogee, s.landing_east, s.landing_north, (s.landing_east - rf.landing_east).hypot(s.landing_north - rf.landing_north), r.evals, wall.as_secs_f64() * 1e3, r.max_quat_norm_error);
                                }
                                Err(e) => println!("tol {rtol:e}/{atol:e} {i:?}/{a:?} {d:?}: FAILED {e}"),
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn dual_deploy_summary_json_and_terminal_speeds() {
        let cfg = load_sample(include_str!("../../../examples/sample.toml"));
        let none = summary_json(&cfg, &sample_summary(), &[]).unwrap();
        assert!(none["main_deploy_time"].is_null() && none["main_deploy_altitude"].is_null());
        let s = sim::Summary { main_deploy_time: Some(61.5), main_deploy_altitude: Some(300.2), ..sample_summary() };
        let j = summary_json(&cfg, &s, &[]).unwrap();
        assert_eq!((j["main_deploy_time"].as_f64(), j["main_deploy_altitude"].as_f64()), (Some(61.5), Some(300.2)));
        // a larger canopy is slower: v ~ 1/sqrt(Cd*S)
        let (drogue, main) = (chute_speed(10.0, 0.5), chute_speed(10.0, 2.0));
        assert!((drogue / main - 2.0).abs() < 1e-9 && main > 0.0);
    }

    #[test]
    fn motor_warnings_reach_the_prepared_warnings() {
        let (mut cfg, _g_cfg) = sample_config("motorwarn");
        let p = prepare(&cfg).unwrap();
        assert!(p.geometry_warnings.iter().all(|w| !w.contains("thrust curve")), "{:?}", p.geometry_warnings);
        std::fs::create_dir_all(&cfg.output.dir).unwrap();
        let eng = cfg.output.dir.join("abrupt.eng");
        std::fs::write(&eng, "ABRUPT 75 500 0 3.0 4.5 X\n0.00 0\n0.20 2400\n2.00 2000\n").unwrap();
        cfg.motor.eng = eng;
        let p = prepare(&cfg).unwrap();
        assert!(p.geometry_warnings.iter().any(|w| w.contains("thrust curve ends at 2000 N")), "{:?}", p.geometry_warnings);
    }

    #[test]
    fn wind_grid_errors_are_kept_listed_and_written_to_the_csv() {
        use sim::dispersion::Case;
        let case = |v: f64, d: f64| Case { descent: Descent::Parachute, wind_speed: v, wind_direction_deg: d };
        let cases: Vec<Case> = (0..6).map(|i| case(7.0, 90.0 * i as f64)).collect();
        let ok = sim::Summary { landing_east: 1.0, landing_north: 2.0, landing_distance: 2.2, landing_time: 10.0, ..sample_summary() };
        let detailed: Vec<std::result::Result<sim::Summary, String>> = vec![
            Ok(ok.clone()),
            Err("integration diverged, state \"NaN\"".into()),
            Ok(ok.clone()),
            Err("e2\nsecond line".into()),
            Err("e3".into()),
            Err("e4".into()),
        ];
        let (results, errors) = split_wind_grid(&cases, detailed);
        assert_eq!(errors.iter().flatten().count(), 4);
        assert!(results[0].landed() && !results[1].landed() && results[1].wind_speed == 7.0 && results[1].wind_direction_deg == 90.0);
        let w = wind_grid_error_warnings(&cases, &errors);
        assert_eq!(w.len(), 4);
        assert!(w[0].starts_with("[IY-O532] wind-grid case 7 m/s from 90\u{b0} (parachute): integration diverged"), "{w:?}");
        assert!(w[3].starts_with("[IY-O533] 1 more wind-grid cases failed") && w[3].contains("error column"), "{w:?}");
        let path_td = TempDir::new("cli_gridcsv");
        let path = path_td.join("cli_gridcsv.csv");
        write_wind_grid_csv(&path, &results, &errors).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let _ = std::fs::remove_file(&path);
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines.len(), 7, "{text}");
        assert!(lines[0].ends_with(",landed,error,stable,broadside_time"));
        assert!(lines[1].ends_with(",true,,true,0.00"), "{}", lines[1]);
        assert!(lines[2].ends_with(",false,\"integration diverged, state \"\"NaN\"\"\",,"), "{}", lines[2]);
        assert!(lines[4].ends_with(",false,e2 second line,,"), "{}", lines[4]);
    }

    #[test]
    fn malformed_set_is_a_usage_error_with_exit_status_2() {
        for bad in ["wind.speed", "=3", "wind..speed=3"] {
            let e = Cli::try_parse_from(["ignisyeet", "sim", "c.toml", "--set", bad]).err().expect("usage error");
            assert_eq!(e.exit_code(), 2, "{bad}");
            assert!(e.to_string().contains("--set"), "{e}");
        }
        assert!(Cli::try_parse_from(["ignisyeet", "sim", "c.toml", "--set", "wind.nosuchkey=3"]).is_ok());
    }

    #[cfg(unix)]
    #[test]
    fn output_directory_of_a_live_run_is_refused() {
        let dir = TempDir::new("cli_lock");
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join(outfile::LOCK_FILE), "1\n").unwrap();
        let mut cfg = Config::from_value(toml::from_str(include_str!("../../../examples/sample.toml")).unwrap(), Some(&dir)).unwrap();
        cfg.output.dir = dir.to_path_buf();
        let e = out_path(&cfg, "trajectory.csv").unwrap_err().to_string();
        assert_eq!(
            e,
            format!("[IY-O031] another ignisyeet run is using {0} (lock file {0}/.ignisyeet.lock, pid 1); wait for it or use a different --out (if no other run is active, delete {0}/.ignisyeet.lock)", dir.display())
        );
    }

    #[test]
    fn set_out_and_aero_table_flags_have_help() {
        use clap::CommandFactory;
        let mut cmd = Cli::command();
        for sub in ["geom", "aero", "sim", "dispersion"] {
            let c = cmd.find_subcommand_mut(sub).unwrap();
            let ids: Vec<String> = c.get_arguments().map(|a| a.get_id().to_string()).collect();
            assert!(ids.contains(&"set".to_string()) && ids.contains(&"out".to_string()), "{sub}: {ids:?}");
            assert_eq!(ids.contains(&"aero_table".to_string()), sub != "geom", "{sub}");
        }
        let cli = Cli::try_parse_from([
            "ignisyeet",
            "sim",
            "c.toml",
            "--set",
            "wind.speed=3",
            "--set",
            "dispersion.mode=monte_carlo",
            "--out",
            "o",
            "--aero-table",
            "t",
        ])
        .unwrap();
        let Cmd::Sim { ov, table, .. } = cli.cmd else { panic!("not sim") };
        assert_eq!(ov.set, vec!["wind.speed=3", "dispersion.mode=monte_carlo"]);
        assert_eq!((ov.out, table.aero_table), (Some(PathBuf::from("o")), Some(PathBuf::from("t"))));
    }

    #[test]
    fn overrides_enter_the_run_hash_but_out_does_not() {
        let dir = TempDir::new("cli_ovhash");
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("c.toml");
        let examples = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
        let text = include_str!("../../../examples/sample.toml")
            .replace("\"sample_rocket.stl\"", &format!("{:?}", examples.join("sample_rocket.stl")))
            .replace("\"sample_motor.eng\"", &format!("{:?}", examples.join("sample_motor.eng")));
        std::fs::write(&path, text).unwrap();
        let load = |set: &[&str], out: Option<&str>| {
            Config::load_with(&path, &config::Overrides { set: set.iter().map(|s| s.to_string()).collect(), out: out.map(PathBuf::from) }).unwrap()
        };
        let plain = load(&[], None);
        let set = load(&["wind.speed=9"], None);
        assert_ne!(run_hash(&plain, RunKind::Flight), run_hash(&set, RunKind::Flight));
        // the same value through --set or in the file: the same hash
        assert_eq!(run_hash(&load(&["wind.speed=4.0"], None), RunKind::Flight), run_hash(&plain, RunKind::Flight));
        assert_eq!(run_hash(&load(&[], Some("elsewhere")), RunKind::Flight), run_hash(&plain, RunKind::Flight));
        assert_ne!(source_hash(&load(&["aero.mach_step=0.04"], None)).unwrap(), source_hash(&plain).unwrap());
    }

    #[test]
    fn aero_table_is_reused_from_another_directory_when_the_key_matches() {
        let (a, _g_a) = sample_config("reuse_a");
        let (mut b, _g_b) = sample_config("reuse_b");
        let _ = std::fs::remove_dir_all(&b.output.dir);
        let built = aero_table(&a, false).unwrap();
        b.aero_table_source = Some(a.output.dir.clone());
        let t = aero_table(&b, false).unwrap();
        assert_eq!(t.meta.source_hash, built.meta.source_hash);
        for f in ["aero_table.csv", "aero_table.json", "geometry.json", "profile.csv", "aero_drag.csv"] {
            assert_eq!(std::fs::read(a.output.dir.join(f)).unwrap(), std::fs::read(b.output.dir.join(f)).unwrap(), "{f}");
        }
        // the copy is an ordinary cache hit afterwards
        b.aero_table_source = None;
        assert_eq!(aero_table(&b, false).unwrap().meta.source_hash, built.meta.source_hash);
        // a table of other aero settings is refused
        let (mut c, _g_c) = sample_config("reuse_c");
        c.aero.mach_step = 0.04;
        c.aero_table_source = Some(a.output.dir.join("aero_table.csv"));
        let e = aero_table(&c, false).unwrap_err().to_string();
        assert!(e.starts_with("[IY-O004] --aero-table: ") && e.contains("was built for another rocket or other aero settings"), "{e}");
        assert!(!c.output.dir.join("aero_table.csv").exists());
        c.aero.mach_step = 0.02;
        assert!(aero_table_for(&c, true, Sub::Aero).unwrap_err().to_string().contains("--aero-table and --force"));
        let (mut missing, _g_missing) = sample_config("reuse_d");
        missing.aero_table_source = Some(missing.output.dir.join("nope.csv"));
        assert!(aero_table(&missing, false).unwrap_err().to_string().contains("--aero-table: cannot load aero table"));
        for d in [&a.output.dir, &b.output.dir, &c.output.dir, &missing.output.dir] {
            let _ = std::fs::remove_dir_all(d);
        }
    }

    #[test]
    fn profile_targets_fly_like_the_wind_grid_case() {
        let (mut cfg, _g_cfg) = sample_config("ptarget");
        cfg.wind.model = sim::WindModel::Profile;
        cfg.wind.profile = Some("wind_profile_example.csv".into());
        cfg.recovery.enabled = false;
        let p = prepare(&cfg).unwrap();
        let mut grid = cfg.dispersion.clone();
        grid.mode = sim::DispersionMode::WindGrid;
        grid.wind_speeds = vec![15.6];
        grid.directions = 4;
        let (cases, results) = sim::dispersion::run(&grid, &simulation(&cfg, &p).unwrap(), false).unwrap();
        let i = cases.iter().position(|c| c.wind_direction_deg == 90.0).unwrap();
        let mut target = cfg.clone();
        target.wind.profile_mean_speed = Some(15.6);
        target.wind.profile_mean_direction_deg = Some(90.0);
        let sim = simulation(&target, &p).unwrap();
        let s = sim.run(Descent::Ballistic, false).unwrap().summary;
        assert_eq!((s.wind_speed, s.wind_direction_deg), (15.6, 90.0));
        let g = &results[i];
        assert_eq!((s.landing_east, s.landing_north, s.apogee), (g.landing_east, g.landing_north, g.apogee));
        assert_eq!(s.wind_scale, g.wind_scale);
        assert!(s.wind_scale.unwrap() > 1.0);
        // the dispersion files name the wind model and the nominal scale
        let j = serde_json::Value::Object(wind_json(&sim.wind));
        assert_eq!((j["wind_model"].as_str(), j["wind_speed"].as_f64(), j["wind_direction_deg"].as_f64()), (Some("profile"), Some(15.6), Some(90.0)));
        assert_eq!(j["wind_scale"].as_f64(), s.wind_scale);
        // the nominal wind at wind.ref_height: the scaled profile there, so that v_max = W * V_lim / speed
        let (ref_h, r) = (sim.wind.ref_height, &j["wind_at_ref_height"]);
        let at = sim.wind.at(ref_h);
        assert_eq!(r["height"].as_f64(), Some(ref_h));
        assert!((r["speed"].as_f64().unwrap() - at.x.hypot(at.y)).abs() < 1e-12 && r["speed"].as_f64().unwrap() > 0.0);
        assert!(r["direction_deg"].as_f64().is_some_and(|d| (0.0..360.0).contains(&d)));
        assert_eq!(summary_json(&target, &s, &[]).unwrap()["wind_model"], "profile");
        let power = serde_json::Value::Object(wind_json(&simulation(&sample_config("ptarget").0, &p).unwrap().wind));
        assert!(power["wind_model"] == "power" && power.get("wind_scale").is_none() && power.get("wind_at_ref_height").is_none());
    }

    // ---- CAD input (`rocket.cad`) -------------------------------------------------------------------------------

    /// The Basic Finner (STL in mm, STEP in mm) with the rocket given as `stl` or as `cad`.
    fn finner_config(cad: bool, out: &Path) -> Config {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/basic_finner");
        let text = include_str!("../../../examples/basic_finner/basic_finner.toml");
        let text =
            if cad { text.replace("stl = \"basic_finner.stl\"", "cad = \"basic_finner.step\"").replace("stl_scale = 0.001", "") } else { text.to_string() };
        let mut cfg = Config::from_value(toml::from_str(&text).unwrap(), Some(&dir)).unwrap();
        cfg.output.dir = out.to_path_buf();
        cfg
    }

    fn gmsh_available(cfg: &Config) -> bool {
        let opt = cfg.cfd_options();
        let ok = cfd::tools::probe_gmsh(cfd::tools::resolve_prefix(&opt).as_deref(), std::slice::from_ref(&cfg.base_dir)).ok();
        if !ok {
            eprintln!("SKIPPED: the gmsh python is not available (set IGNISYEET_CFD_PREFIX or aero.cfd.prefix), so rocket.cad cannot be read");
        }
        ok
    }

    #[test]
    fn a_cad_rocket_gives_the_geometry_and_barrowman_table_of_its_stl() {
        let (stl_out, cad_out) = (TempDir::new("cad_eq_stl"), TempDir::new("cad_eq_cad"));
        let (stl, cad) = (finner_config(false, &stl_out), finner_config(true, &cad_out));
        if !gmsh_available(&cad) {
            return;
        }
        let (a, b) = (geometry(&stl).unwrap(), geometry(&cad).unwrap());
        let close = |name: &str, x: f64, y: f64, rel: f64| assert!((x - y).abs() <= rel * x.abs().max(1e-12), "{name}: STL {x} CAD {y}");
        close("length", a.length, b.length, 1e-4);
        close("ref_radius", a.ref_radius, b.ref_radius, 1e-3);
        close("volume", a.volume, b.volume, 1e-3);
        close("nose.length", a.nose.length, b.nose.length, 1e-3);
        assert_eq!(a.frame.aft_direction.map(f64::round), b.frame.aft_direction.map(f64::round));
        let (fa, fb) = (a.fins.as_ref().unwrap(), b.fins.as_ref().unwrap());
        assert_eq!(fa.count, fb.count);
        // The trailing-edge thickness is read on the last slice of the root, a fraction of a millimetre before the edge, where
        // the wedge is a little thinner: it depends on where the slices fall, and the tolerance is wider.
        for (n, x, y, rel) in [
            ("root_chord", fa.root_chord, fb.root_chord, 5e-3),
            ("tip_chord", fa.tip_chord, fb.tip_chord, 5e-3),
            ("span", fa.span, fb.span, 5e-3),
            ("thickness", fa.thickness, fb.thickness, 5e-3),
            ("te_thickness", fa.trailing_edge_thickness(), fb.trailing_edge_thickness(), 1e-2),
            ("x_le_root", fa.x_le_root, fb.x_le_root, 5e-3),
        ] {
            close(n, x, y, rel);
        }
        assert!((fa.sweep - fb.sweep).abs() < 1e-4, "sweep {} {}", fa.sweep, fb.sweep);
        // The radius profile: the largest difference is a small fraction of the radius (the CAD surface is cut by
        // the slices as inscribed polygons, so its radius is the lower one by a fraction of a percent at most).
        assert_eq!(a.profile.len(), b.profile.len());
        let worst = a.profile.iter().zip(&b.profile).map(|(p, q)| (p.r - q.r).abs()).fold(0.0, f64::max);
        assert!(worst < 2e-3 * a.ref_radius, "profile differs by {worst} m");
        // Barrowman coefficients from both tables.
        let (ta, tb) = (aero_table(&stl, true).unwrap(), aero_table(&cad, true).unwrap());
        for (m, alpha) in [(0.3, 0.0), (0.8, 4.0), (2.0, 4.0)] {
            let (p, q) = (ta.lookup(m, alpha), tb.lookup(m, alpha));
            close("cna", p.cna, q.cna, 2e-3);
            assert!((p.xcp - q.xcp).abs() < 1e-3 * a.length, "xcp {} {}", p.xcp, q.xcp);
            assert!((p.cn - q.cn).abs() < 2e-3 * p.cn.abs().max(1e-3) + 1e-4, "cn {} {}", p.cn, q.cn);
        }
    }

    #[test]
    fn a_cad_rocket_in_another_unit_is_read_with_cad_unit() {
        let out = TempDir::new("cad_unit");
        let mut cfg = finner_config(true, &out);
        if !gmsh_available(&cfg) {
            return;
        }
        // The file declares millimetres; reading it as metres makes the rocket 1000 times too large.
        cfg.rocket.cad_unit = cfd::StepUnit::M;
        let e = format!("{:#}", geometry(&cfg).unwrap_err());
        assert!(e.contains("[IY-O005]") && e.contains("rocket.cad_unit"), "{e}");
        cfg.rocket.cad_unit = cfd::StepUnit::Mm;
        assert!((geometry(&cfg).unwrap().length - 0.3).abs() < 1e-4);
    }

    #[test]
    fn a_missing_cad_file_is_a_coded_error() {
        let out = TempDir::new("cad_missing");
        let mut cfg = finner_config(true, &out);
        cfg.rocket.cad = Some("no_such_rocket.step".into());
        let e = format!("{:#}", load_rocket_triangles(&cfg).unwrap_err());
        assert!(e.contains("[IY-G016] cannot read the CAD file") && e.contains("no_such_rocket.step"), "{e}");
        assert!(format!("{:#}", source_hash(&cfg).unwrap_err()).contains("[IY-G016]"));
    }

    #[test]
    fn the_cad_file_enters_the_cache_keys_and_is_the_cfd_wall_by_default() {
        let out = TempDir::new("cad_keys");
        let mut cfg = finner_config(true, &out);
        cfg.aero.method = config::AeroMethod::Cfd;
        cfg.aero.cfd.surface = cfd::SurfaceKind::Step;
        cfg.aero.cfd.step_file = PathBuf::new();
        cfg.aero.cfd.base_treatment = Some(cfd::BaseTreatment::Fairing);
        let o = cfg.cfd_options();
        assert_eq!(o.step_file, cfg.resolve(Path::new("basic_finner.step")));
        // The geometry file is what the run hash covers.
        assert_eq!(cfg.resolve(cfg.rocket.geometry_file()), o.step_file);
    }
}
