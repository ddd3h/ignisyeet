// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Rich (terminal) renderings of the configuration and of the results.

use crate::config::{AeroMethod, Config};
use crate::ui::{fmt_dur, pad, pad_left, short_path, ui, Panel};
use aero::AeroTable;
use console::{style, StyledObject};
use geom::Geometry;
use serde::Serialize;
use sim::dispersion::{Case, McSummary};
use sim::{Descent, Motor, Summary};
use std::time::Duration;

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Sub {
    Geom,
    Aero,
    Sim,
    Dispersion,
}

/// Serialized (TOML spelling) name of an enum value.
fn name<T: Serialize>(x: &T) -> String {
    serde_json::to_value(x).ok().and_then(|v| v.as_str().map(str::to_string)).unwrap_or_default()
}

/// Bold number followed by a dim unit.
pub fn val(n: impl std::fmt::Display, unit: &str) -> String {
    if unit.is_empty() {
        style(n).bold().to_string()
    } else {
        format!("{} {}", style(n).bold(), style(unit).dim())
    }
}

fn dim(s: impl std::fmt::Display) -> StyledObject<String> {
    style(s.to_string()).dim()
}

fn sep() -> String {
    format!(" {} ", dim(ui().g().dot))
}

pub fn config_panel(cfg: &Config, config_path: &std::path::Path, sub: Sub, motor: Option<&Motor>) -> Panel {
    let mut p = Panel::new("Configuration");
    let flight = matches!(sub, Sub::Sim | Sub::Dispersion);
    let s = sep();
    p.section("Input");
    p.row("config", short_path(config_path));
    let (label, how) = if cfg.rocket.cad.is_some() {
        ("CAD", format!("(unit {}, nose {})", format!("{:?}", cfg.rocket.cad_unit).to_lowercase(), cfg.rocket.nose_direction))
    } else {
        ("STL", format!("(scale {}, nose {})", cfg.rocket.stl_scale, cfg.rocket.nose_direction))
    };
    p.row(label, format!("{} {}", short_path(&cfg.resolve(cfg.rocket.geometry_file())), dim(how)));
    if flight {
        let eng = short_path(&cfg.resolve(&cfg.motor.eng));
        match motor {
            Some(m) => {
                p.row("motor", format!("{}  {}", style(&m.name).bold(), dim(eng)));
                p.row(
                    "",
                    format!(
                        "{}{s}{}{s}{}{s}{}",
                        val(format!("{:.1}", m.total_impulse()), "N s"),
                        val(format!("{:.2}", m.burn_time()), "s burn"),
                        val(format!("{:.0}", m.total_impulse() / m.burn_time().max(1e-9)), "N avg"),
                        val(format!("{:.3}", m.propellant_mass), "kg propellant")
                    ),
                );
            }
            None => {
                p.row("motor", eng);
            }
        }
    }

    p.section("Resources");
    let r = cfg.resources.resolve();
    p.row("threads", val(r.threads, &format!("of {} available", r.available)));
    p.row("memory", r.memory_bytes.map(|b| format!("{:.1} GB budget", b as f64 / 1e9)).unwrap_or_else(|| "available memory (detected)".into()));
    p.row("nice", r.nice.to_string());

    if flight {
        p.section("Rocket");
        let r = &cfg.rocket;
        p.row(
            "dry mass",
            format!(
                "{}{s}CG {}{s}Ixx {}{s}Iyy {}",
                val(format!("{:.3}", r.dry_mass), "kg"),
                val(format!("{:.3}", r.cg_dry), "m"),
                val(r.ixx_dry, "kg m2"),
                val(r.iyy_dry, "kg m2")
            ),
        );
        p.row("extra Cd", format!("{}{s}motor aft_x {}", val(r.extra_cd, ""), cfg.motor.aft_x.map_or("body length".to_string(), |x| format!("{x} m"))));
        if r.izz_dry.is_some() || r.ixy_dry != 0.0 || r.ixz_dry != 0.0 || r.iyz_dry != 0.0 {
            let izz = r.izz_dry.unwrap_or(r.iyy_dry);
            p.row("inertia", format!("Izz {}{s}Ixy {}{s}Ixz {}{s}Iyz {}", val(izz, "kg m2"), val(r.ixy_dry, ""), val(r.ixz_dry, ""), val(r.iyz_dry, "")));
        }
        if r.cg_lateral_dry != [0.0, 0.0] || r.cant_deg() != 0.0 {
            p.row("asymmetry", format!("CG y {} z {}{s}fin cant {}", val(r.cg_lateral_dry[0], "m"), val(r.cg_lateral_dry[1], "m"), val(r.cant_deg(), "deg")));
        }
        let mo = &cfg.motor;
        if mo.misalignment_deg != 0.0 || mo.misalignment_offset != [0.0, 0.0] {
            p.row(
                "thrust line",
                format!(
                    "tilt {} toward {}{s}offset y {} z {}",
                    val(mo.misalignment_deg, "deg"),
                    val(mo.misalignment_azimuth_deg, "deg"),
                    val(mo.misalignment_offset[0], "m"),
                    val(mo.misalignment_offset[1], "m")
                ),
            );
        }
    } else {
        p.section("Geometry");
        let fin = if let Some(o) = &cfg.rocket.fin_override {
            format!(
                "override ({} fields)",
                [
                    o.count.is_some(),
                    o.root_chord.is_some(),
                    o.tip_chord.is_some(),
                    o.span.is_some(),
                    o.sweep.is_some(),
                    o.thickness.is_some(),
                    o.te_thickness.is_some(),
                    o.x_le_root.is_some(),
                    o.cant_deg.is_some()
                ]
                .iter()
                .filter(|b| **b)
                .count()
            )
        } else {
            "auto-detect".to_string()
        };
        p.row("slices", format!("{}{s}fin threshold {}{s}fins {}", val(cfg.aero.n_slices, ""), val(cfg.aero.fin_threshold, ""), fin));
    }

    if flight {
        let l = &cfg.launch;
        p.section("Launch");
        p.row(
            "site",
            format!(
                "{}, {}{s}{} {}",
                val(format!("{:.4}", l.latitude), "N"),
                val(format!("{:.4}", l.longitude), "E"),
                val(format!("{:.0}", l.altitude), "m"),
                dim("ASL")
            ),
        );
        p.row(
            "rail",
            format!(
                "{}{s}elevation {}{s}azimuth {}",
                val(format!("{:.1}", l.rail_length), "m"),
                val(format!("{:.1}", l.elevation_deg), "deg"),
                val(format!("{:.0}", l.azimuth_deg), "deg")
            ),
        );
        if l.roll_deg != 0.0 {
            p.row("launch roll", val(l.roll_deg, "deg"));
        }
        p.section("Recovery");
        if cfg.recovery.enabled {
            p.row(
                "parachute",
                format!("Cd*S {}{s}deploys {} after apogee", val(format!("{:.2}", cfg.recovery.cd_s), "m2"), val(format!("{:.1}", cfg.recovery.delay), "s")),
            );
            if let Some((cd_s, alt)) = cfg.recovery.main() {
                p.row("main parachute", format!("main Cd*S {}{s}deploys at {}", val(format!("{:.2}", cd_s), "m2"), val(format!("{:.0}", alt), "m")));
            }
            let v = |cd_s: f64| crate::chute_speed(cfg.rocket.dry_mass, cd_s);
            let speeds = match cfg.recovery.main_cd_s {
                Some(main) => format!("drogue {}{s}main {}", val(format!("{:.1}", v(cfg.recovery.cd_s)), "m/s"), val(format!("{:.1}", v(main)), "m/s")),
                None => val(format!("{:.1}", v(cfg.recovery.cd_s)), "m/s").to_string(),
            };
            p.row("terminal speed", format!("{speeds} {}", dim("(sea level, dry mass)")));
        } else {
            p.row("parachute", dim("disabled (ballistic descent)").to_string());
        }
    }

    if matches!(sub, Sub::Aero | Sub::Sim | Sub::Dispersion) {
        let a = &cfg.aero;
        p.section("Aerodynamics");
        let m = style(name(&a.method)).bold().magenta().to_string();
        match a.method {
            AeroMethod::Table => {
                p.row("method", format!("{m}{s}{}", a.table.as_ref().map(|t| short_path(&cfg.resolve(t))).unwrap_or_default()));
            }
            _ => {
                p.row("method", format!("{m}{s}roughness {}{s}extra Cd {}", val(cfg.rocket.roughness * 1e6, "um"), val(cfg.rocket.extra_cd, "")));
                p.row(
                    "grid",
                    format!(
                        "Mach {} .. {} step {}{s}alpha 0 .. {} step {} deg",
                        val(a.mach_min, ""),
                        val(a.mach_max, ""),
                        val(a.mach_step, ""),
                        val(a.alpha_max_deg, ""),
                        val(a.alpha_step_deg, "")
                    ),
                );
                if a.table_kind == aero::table::TableKind::General {
                    p.row("table", format!("{}{s}α ±180, β ±90 deg{s}Mach step {}", style("general").bold(), val(a.general_mach_step, "")));
                }
                if a.method == AeroMethod::Barrowman && !a.fin_body_carryover.is_none() {
                    p.row("carry-over", format!("fin lift onto the body: {} {}", style(name(&a.fin_body_carryover)).bold(), dim("(subsonic)")));
                }
            }
        }
        if a.method == AeroMethod::Cfd {
            let c = &a.cfd;
            let surface = match c.surface {
                cfd::SurfaceKind::Step => {
                    format!("step ({})", cfg.cfd_options().step_file.file_name().map(|f| f.to_string_lossy().into_owned()).unwrap_or_default())
                }
                _ => name(&c.surface),
            };
            p.row(
                "cfd",
                format!("{}{s}surface {}{s}{}", style(name(&c.model)).bold(), style(surface).bold(), if c.symmetry { "half model" } else { "full model" }),
            );
            let ms: Vec<String> = c.machs.iter().map(|m| format!("{m}")).collect();
            let al: Vec<String> = c.alphas_deg.iter().map(|m| format!("{m}")).collect();
            p.row("cfd cases", format!("Mach [{}]{s}alpha [{}] deg", ms.join(", "), al.join(", ")));
            let level = if c.size_factor == 1.0 { String::new() } else { format!("{s}size factor {}", val(c.size_factor, "")) };
            p.row("cfd mesh", format!("wall {}{s}farfield {} L{s}y+ {}{level}", val(c.wall_size * 1e3, "mm"), val(c.farfield, ""), val(c.yplus, "")));
            p.row(
                "cfd solver",
                format!(
                    "{} iter{s}CFL {}{s}res {}{s}{} ranks x {} cases",
                    val(c.iterations, ""),
                    val(c.cfl, ""),
                    val(c.convergence, ""),
                    val(c.ranks_per_case, ""),
                    val(c.parallel_cases, "")
                ),
            );
        }
        if a.method == AeroMethod::Panel {
            let q = &a.panel;
            p.row(
                "panel mesh",
                format!(
                    "{} x {} body{s}fin {} x {}{s}wake {} L",
                    val(q.body_axial, ""),
                    val(q.body_circ, ""),
                    val(q.fin_chord, ""),
                    val(q.fin_span, ""),
                    val(q.wake_length, "")
                ),
            );
            let ms: Vec<String> = q.subsonic_machs.iter().map(|m| format!("{m}")).collect();
            p.row("panel Mach", format!("subsonic [{}]", ms.join(", ")));
            p.row("transonic", format!("blend {} .. {}", q.transonic[0], q.transonic[1]));
        }
    }

    if flight {
        p.section("Environment");
        p.row("earth", format!("{}{s}gravity {}", style(name(&cfg.earth.model)).bold(), style(name(&cfg.earth.gravity)).bold()));
        let at = &cfg.atmosphere;
        p.row(
            "atmosphere",
            match at.model {
                sim::env::AtmosphereKind::Us1976 => format!("{}{s}dT {}", style("us1976").bold(), val(at.temperature_offset, "K")),
                sim::env::AtmosphereKind::Constant => {
                    format!("{}{s}rho {}{s}a {}", style("constant").bold(), val(at.density, "kg/m3"), val(at.sound_speed, "m/s"))
                }
            },
        );
        let w = &cfg.wind;
        let detail = match w.model {
            sim::WindModel::Constant => String::new(),
            sim::WindModel::Power => format!("{s}ref {} m, n = {}", w.ref_height, w.exponent),
            sim::WindModel::Log => format!("{s}ref {} m, z0 = {} m", w.ref_height, w.roughness_length),
            sim::WindModel::Profile => format!("{s}{}", w.profile.as_ref().map(|p| short_path(&cfg.resolve(p))).unwrap_or_default()),
        };
        // For a profile, wind.speed / direction_deg are not used: show the mean-wind targets (or the table as is).
        let speed_dir = if w.model == sim::WindModel::Profile {
            let sp = w.profile_mean_speed.map(|v| val(format!("{v:.1}"), "m/s")).unwrap_or_else(|| "table speeds".to_string());
            let dir = w.profile_mean_direction_deg.map(|v| val(format!("{v:.0}"), "deg")).unwrap_or_else(|| "table directions".to_string());
            format!("mean {sp} from {dir}")
        } else {
            format!("{} from {}", val(format!("{:.1}", w.speed), "m/s"), val(format!("{:.0}", w.direction_deg), "deg"))
        };
        p.row("wind", format!("{}{s}{}{}", style(name(&w.model)).bold(), speed_dir, detail));

        p.section("Integration");
        let c = &cfg.sim;
        let tol = if c.integrator.is_adaptive() { format!("{s}rtol {:e}{s}atol {:e}", c.rtol, c.atol) } else { String::new() };
        let dt = if c.integrator.is_adaptive() { String::new() } else { format!("{s}dt {}", val(c.dt, "s")) };
        p.row("integrator", format!("{}{s}attitude {}{dt}{tol}", style(name(&c.integrator)).bold(), style(name(&c.attitude)).bold()));
        p.row("limits", format!("max time {}{s}output every {}", val(c.max_time, "s"), val(c.output_interval, "s")));
        if c.quasi_steady {
            p.row("aerodynamics", style("quasi-steady only (no apparent-mass, Magnus or CN_q terms)").yellow().to_string());
        }
        // The thrust-line check runs in `sim` only; a row appears when it differs from the default.
        let tl = &c.thrust_line_check;
        if sub == Sub::Sim && *tl != crate::config::ThrustLineCheckCfg::default() {
            let text =
                if tl.enabled { format!("tilt {}{s}warn above {} %", val(tl.tilt_deg, "deg"), tl.warn_percent) } else { style("off").yellow().to_string() };
            p.row("thrust-line check", text);
        }
        if let Some(r) = &cfg.research {
            let text = if r.enabled {
                let n = |k: usize, one: &str, many: &str| format!("{k} {}", if k == 1 { one } else { many });
                let mut parts = vec![n(r.force.len(), "force", "forces"), n(r.moment.len(), "moment", "moments")];
                if r.roll.is_some() {
                    parts.push("roll-rate tracking".to_string());
                }
                style(format!("{} (not a prediction)", parts.join(", "))).yellow().to_string()
            } else {
                style("off (enabled = false)").dim().to_string()
            };
            p.row("research", text);
        }
    }

    if sub == Sub::Dispersion {
        let d = &cfg.dispersion;
        p.section("Dispersion");
        let modes = if cfg.recovery.enabled { 2 } else { 1 };
        match d.mode {
            sim::DispersionMode::WindGrid => {
                let sp: Vec<String> = d.wind_speeds.iter().map(|v| format!("{v}")).collect();
                p.row(
                    "mode",
                    format!(
                        "{}{s}{} speeds x {} directions x {} descent = {}",
                        style("wind_grid").bold().magenta(),
                        d.wind_speeds.len(),
                        d.directions,
                        modes,
                        val(d.wind_speeds.len() * d.directions * modes, "runs")
                    ),
                );
                p.row("speeds", format!("[{}] m/s", sp.join(", ")));
            }
            sim::DispersionMode::MonteCarlo => {
                let m = &d.monte_carlo;
                p.row(
                    "mode",
                    format!(
                        "{}{s}{} samples x {} descent = {}{s}seed {}",
                        style("monte_carlo").bold().magenta(),
                        val(m.samples, ""),
                        modes,
                        val(m.samples * modes, "runs"),
                        m.seed
                    ),
                );
            }
        }
    }

    p.section("Output");
    p.row("directory", short_path(&cfg.out_dir()));
    p.row("KML", if cfg.output.kml { style("on").green().to_string() } else { dim("off").to_string() });
    p.row("HTML report", if cfg.output.html { style("on").green().to_string() } else { dim("off").to_string() });
    p
}

/// Warning text of [`sim::RollResonance`]: the roll rate crossed the pitch natural frequency
/// during the ascent with a trim forcing present.
pub fn roll_resonance(r: &sim::RollResonance) -> String {
    let g = ui().g();
    let more = if r.crossings > 1 { format!(", {}x", r.crossings) } else { String::new() };
    format!(
        "{} {}",
        style(g.warn).yellow().bold(),
        style(format!("p = omega_n {:.1} rad/s at {:.2} s, Mach {:.2}{more}", r.frequency, r.t, r.mach)).yellow().bold()
    )
}

fn stability(cal: f64) -> String {
    let g = ui().g();
    let txt = format!("{cal:.2} cal");
    if !cal.is_finite() {
        dim("n/a").to_string()
    } else if cal < 0.0 {
        format!("{}  {} {}", style(txt).red().bold(), style(g.bad).red().bold(), style("UNSTABLE").red().bold())
    } else if cal < 1.0 {
        format!("{}  {} {}", style(txt).red().bold(), style(g.bad).red().bold(), style("low static margin (< 1.0 cal)").red())
    } else if cal < 1.5 {
        format!("{}  {} {}", style(txt).yellow().bold(), style(g.warn).yellow().bold(), style("marginal (< 1.5 cal)").yellow())
    } else {
        format!("{}  {}", style(txt).green().bold(), style(g.ok).green())
    }
}

pub fn geometry_panel(g: &Geometry) -> Panel {
    let s = sep();
    let mut p = Panel::new("Geometry");
    p.row("length", val(format!("{:.4}", g.length), "m"));
    p.row("diameter", format!("{}{s}ref area {}", val(format!("{:.4}", 2.0 * g.ref_radius), "m"), val(format!("{:.6}", g.ref_area), "m2")));
    p.row(
        "nose",
        format!(
            "length {}{s}joint angle {}{s}volume ratio {}",
            val(format!("{:.4}", g.nose.length), "m"),
            val(format!("{:.2}", g.nose.joint_half_angle_deg), "deg"),
            val(format!("{:.3}", g.nose.volume_ratio), "")
        ),
    );
    if let Some(b) = &g.boattail {
        p.row("boattail", format!("length {}{s}r {:.4} -> {:.4} m", val(format!("{:.4}", b.length), "m"), b.r_fore, b.r_aft));
    }
    match &g.fins {
        Some(f) => {
            p.row(
                "fins",
                format!(
                    "{} x root {} tip {} span {}",
                    val(f.count, ""),
                    val(format!("{:.4}", f.root_chord), "m"),
                    val(format!("{:.4}", f.tip_chord), "m"),
                    val(format!("{:.4}", f.span), "m")
                ),
            );
            let te = if (f.trailing_edge_thickness() - f.thickness).abs() > 5e-5 {
                format!("{s}trailing edge {:.4} m", f.trailing_edge_thickness())
            } else {
                String::new()
            };
            p.row("", format!("sweep {:.4} m{s}thickness {:.4} m{te}{s}at x {:.4} m", f.sweep, f.thickness, f.x_le_root));
        }
        None => {
            p.row("fins", dim("none detected").to_string());
        }
    }
    p
}

pub fn geometry_detail(g: &Geometry) -> String {
    let fins = g.fins.as_ref().map_or("no fins".to_string(), |f| format!("{} fins", f.count));
    format!("L {:.3} m {d} D {:.4} m {d} {fins}", g.length, 2.0 * g.ref_radius, d = ui().g().dot)
}

/// (CNa [/rad], Xcp \[m\], CA power-off, CA power-on) at `mach` for alpha -> 0. A general table has no
/// axisymmetric lookup, so CNa and Xcp come from its six-component coefficients at a small angle of attack.
fn preview(t: &AeroTable, mach: f64) -> (f64, f64, f64, f64) {
    if t.kind() == aero::table::TableKind::Axisymmetric {
        let c = t.lookup(mach, 0.0);
        return (c.cna, c.xcp, c.ca_off, c.ca_on);
    }
    let a = 1f64.to_radians();
    let c = t.lookup6(mach, a, 0.0);
    let cna = c.cz.abs() / a;
    let xcp = if c.cz.abs() > 1e-12 { c.cm * t.meta.ref_diameter / c.cz } else { f64::NAN };
    let c0 = t.lookup6(mach, 0.0, 0.0);
    (cna, xcp, -c0.cx_off, -c0.cx_on)
}

/// Coefficient preview of an aerodynamic table (alpha -> 0).
pub fn table_panel(t: &AeroTable, elapsed: Option<Duration>) -> Panel {
    let s = sep();
    let mut p = Panel::new("Aerodynamic table");
    let m = &t.meta;
    p.row(
        "rows",
        format!(
            "{}{s}Mach {} x alpha {}{}",
            val(t.rows(), ""),
            val(m.machs.len(), ""),
            val(m.alphas_deg.len(), ""),
            elapsed.map_or(String::new(), |e| format!("{s}built in {}", fmt_dur(e)))
        ),
    );
    p.row(
        "reference",
        format!(
            "D {}{s}A {}{s}L {}",
            val(format!("{:.4}", m.ref_diameter), "m"),
            val(format!("{:.6}", m.ref_area), "m2"),
            val(format!("{:.4}", m.length), "m")
        ),
    );
    p.text("");
    let hdr = format!(
        "{}{}{}{}{}",
        pad_left("Mach", 6),
        pad_left("CNa [/rad]", 13),
        pad_left("Xcp [m]", 11),
        pad_left("CA power-off", 15),
        pad_left("CA power-on", 14)
    );
    p.text(style(hdr).dim().underlined().to_string());
    let lo = m.machs.first().copied().unwrap_or(0.0);
    let hi = m.machs.last().copied().unwrap_or(0.0);
    for target in [0.1, 0.3, 0.6, 0.9, 1.2, 2.0, 3.0] {
        if target < lo - 1e-9 || target > hi + 1e-9 {
            continue;
        }
        let (cna, xcp, ca_off, ca_on) = preview(t, target);
        p.text(format!(
            "{}{}{}{}{}",
            pad_left(&style(format!("{target:.1}")).cyan().bold().to_string(), 6),
            pad_left(&format!("{cna:.3}"), 13),
            pad_left(&format!("{xcp:.4}"), 11),
            pad_left(&format!("{ca_off:.3}"), 15),
            pad_left(&format!("{ca_on:.3}"), 14)
        ));
    }
    p
}

pub fn panel_report_panel(r: &panel::PanelReport) -> Panel {
    let s = sep();
    let mut p = Panel::new("Panel method");
    p.row(
        "mesh",
        format!("{} panels + {} wake panels{s}solves took {}", val(r.panels, ""), val(r.wake_panels, ""), val(format!("{:.2}", r.solve_seconds), "s")),
    );
    p.text("");
    p.text(style(format!("{}{}{}", pad_left("Mach", 6), pad_left("CNa [/rad]", 13), pad_left("Xcp [m]", 11))).dim().underlined().to_string());
    for x in &r.subsonic {
        p.text(format!(
            "{}{}{}",
            pad_left(&style(format!("{:.2}", x.mach)).cyan().bold().to_string(), 6),
            pad_left(&format!("{:.3}", x.cna), 13),
            pad_left(&format!("{:.4}", x.xcp), 11)
        ));
    }
    p
}

pub fn flight_panel(sm: &Summary, descent: Descent, g_lat_lon: bool) -> Panel {
    let s = sep();
    let title = format!("Flight result {} {} descent", ui().g().dot, if descent == Descent::Ballistic { "ballistic" } else { "parachute" });
    let mut p = Panel::new(title);
    p.row("wind", format!("{} from {}", val(format!("{:.1}", sm.wind_speed), "m/s"), val(format!("{:.0}", sm.wind_direction_deg), "deg")));
    p.row(
        "rail exit",
        format!(
            "{}{s}{}{s}stability {}",
            val(format!("{:.2}", sm.rail_exit_time), "s"),
            val(format!("{:.1}", sm.rail_exit_speed), "m/s"),
            stability(sm.stability_at_rail_exit)
        ),
    );
    if sm.burnout_time.is_finite() {
        p.row("burnout", val(format!("{:.2}", sm.burnout_time), "s"));
    } else {
        p.row("burnout", dim("not reached (the flight ended before the end of the thrust curve)").to_string());
    }
    p.row(
        "max speed",
        format!(
            "{} {}{s}max q {}",
            style(format!("{:.1} m/s", sm.max_speed)).bold().yellow(),
            dim(format!("(Mach {:.2})", sm.max_mach)),
            val(format!("{:.1}", sm.max_dyn_pressure / 1000.0), "kPa")
        ),
    );
    // Minimum over the rail exit and the free flight (the rail-exit value is in the row above).
    let at = if sm.static_margin_min_t.is_finite() && sm.static_margin_min_mach.is_finite() {
        format!("{s}at {}, Mach {}", val(format!("{:.2}", sm.static_margin_min_t), "s"), val(format!("{:.2}", sm.static_margin_min_mach), ""))
    } else {
        String::new()
    };
    p.row("min margin", format!("{}{at}", stability(crate::static_margin_min(sm))));
    if let Some(r) = &sm.roll_resonance {
        p.row("roll resonance", roll_resonance(r));
    }
    p.row("apogee", format!("{} {}{s}at {}", style(format!("{:.1} m", sm.apogee)).bold().green(), dim("AGL"), val(format!("{:.2}", sm.apogee_time), "s")));
    if let (Some(t), Some(h)) = (sm.main_deploy_time, sm.main_deploy_altitude) {
        p.row("main deploy", format!("{} {}{s}at {}", style(format!("{h:.1} m")).bold().green(), dim("AGL"), val(format!("{t:.2}"), "s")));
    }
    if !sm.landed() {
        p.row("landing", style("DID NOT LAND within sim.max_time").red().bold().to_string());
        return p;
    }
    p.row(
        "landing",
        format!(
            "E {} N {}{s}{} downrange",
            val(format!("{:.1}", sm.landing_east), "m"),
            val(format!("{:.1}", sm.landing_north), "m"),
            style(format!("{:.0} m", sm.landing_distance)).bold().cyan()
        ),
    );
    p.row("", format!("t = {}{s}impact speed {}", val(format!("{:.1}", sm.landing_time), "s"), val(format!("{:.1}", sm.landing_speed), "m/s")));
    if g_lat_lon {
        p.row("", dim(format!("{:.6}, {:.6}", sm.landing_lat, sm.landing_lon)).to_string());
    }
    p
}

pub fn wind_grid_panel(cases: &[Case], results: &[Summary], elapsed: Duration) -> Panel {
    let s = sep();
    let mut p = Panel::new("Dispersion result");
    p.row("cases", format!("{}{s}{}", val(results.len(), "runs"), dim(format!("in {}", fmt_dur(elapsed)))));
    p.text("");
    let w = [11, 7, 13, 11, 22];
    let hdr = format!(
        "{}{}{}{}{}",
        pad("descent", w[0]),
        pad_left("cases", w[1]),
        pad_left("max landing", w[2]),
        pad_left("mean", w[3]),
        pad_left("worst case", w[4])
    );
    p.text(style(hdr).dim().underlined().to_string());
    let mut modes: Vec<Descent> = Vec::new();
    for c in cases {
        if !modes.contains(&c.descent) {
            modes.push(c.descent);
        }
    }
    for &m in &modes {
        let idx: Vec<usize> = (0..cases.len()).filter(|&i| cases[i].descent == m).collect();
        let landed: Vec<usize> = idx.iter().copied().filter(|&i| results[i].landed()).collect();
        let failed = idx.len() - landed.len();
        let nm = if m == Descent::Ballistic { style("ballistic").red() } else { style("parachute").green() };
        if landed.is_empty() {
            p.text(format!("{}{}{}", pad(&nm.bold().to_string(), w[0]), pad_left(&idx.len().to_string(), w[1]), style("  NO CASE LANDED").red().bold()));
            continue;
        }
        let (worst, far) = landed.iter().map(|&i| (i, results[i].landing_distance)).fold((landed[0], 0.0), |a, b| if b.1 > a.1 { b } else { a });
        let mean = landed.iter().map(|&i| results[i].landing_distance).sum::<f64>() / landed.len() as f64;
        let far_txt = if failed > 0 { format!("\u{2265} {far:.1} m") } else { format!("{far:.1} m") };
        p.text(format!(
            "{}{}{}{}{}",
            pad(&nm.bold().to_string(), w[0]),
            pad_left(&idx.len().to_string(), w[1]),
            pad_left(&style(far_txt).bold().cyan().to_string(), w[2]),
            pad_left(&format!("{mean:.1} m"), w[3]),
            pad_left(&dim(format!("{:.0} m/s from {:.0} deg", cases[worst].wind_speed, cases[worst].wind_direction_deg)).to_string(), w[4])
        ));
        if failed > 0 {
            p.text(style(format!("  {failed} of {} cases did not land: the maximum is a lower bound", idx.len())).red().bold().to_string());
        }
    }
    p
}

/// Shown instead of the error ellipses when fewer than two samples landed.
/// Shown instead of the P99.9 landing distance of fewer than 1000 landed samples.
pub const P999_NA: &str = "n/a (needs \u{2265} 1000 landed samples)";
/// The same for the narrow panel row.
pub const P999_NA_SHORT: &str = "n/a (needs 1000+)";
pub const ELLIPSE_NA: &str = "n/a (needs at least 2 landed samples)";

pub fn monte_carlo_panel(sm: &McSummary, elapsed: Duration, n_rows: usize) -> Panel {
    let s = sep();
    let mut p = Panel::new("Monte Carlo result");
    p.spaced = true;
    p.row(
        "runs",
        format!(
            "{} samples x {} descent modes = {}{s}{}",
            val(sm.samples, ""),
            sm.descents.len(),
            val(n_rows, "runs"),
            dim(format!("in {}", fmt_dur(elapsed)))
        ),
    );
    for d in &sm.descents {
        let nm = if d.descent == Descent::Ballistic { style("Ballistic").red().bold() } else { style("Parachute").green().bold() };
        p.section(&nm.to_string());
        let failed = if d.failed > 0 { style(format!("{} failed or did not land", d.failed)).red().bold().to_string() } else { dim("0 failed").to_string() };
        p.row("samples", format!("{} ok{s}{failed}", val(d.landing.n, "")));
        if !d.complete {
            p.row("", style("STATISTICS INCOMPLETE (missing samples excluded)").red().bold().to_string());
        }
        if d.landing.n == 0 {
            continue;
        }
        let (e1, e3) = (d.landing.ellipse_1sigma, d.landing.ellipse_3sigma);
        p.row("mean landing", format!("E {} N {}", val(format!("{:.1}", d.landing.mean_east), "m"), val(format!("{:.1}", d.landing.mean_north), "m")));
        p.row(
            "apogee",
            format!(
                "{} {} {}",
                style(format!("{:.1} m", d.apogee_mean)).bold().green(),
                dim("+-"),
                if d.apogee_std.is_finite() { val(format!("{:.1}", d.apogee_std), "m") } else { dim("n/a").to_string() }
            ),
        );
        if d.landing.n < 2 {
            p.row("1/3-sigma", ELLIPSE_NA.to_string());
        } else {
            p.row(
                "1-sigma",
                format!(
                    "{} x {}{s}bearing {} deg",
                    val(format!("{:.1}", e1.semi_major), "m"),
                    val(format!("{:.1}", e1.semi_minor), "m"),
                    val(format!("{:.0}", e1.major_axis_bearing_deg), "")
                ),
            );
            p.row("3-sigma", format!("{} x {}", val(format!("{:.1}", e3.semi_major), "m"), val(format!("{:.1}", e3.semi_minor), "m")));
        }
        let bound = if d.max_landing_distance_is_lower_bound { "\u{2265} " } else { "" };
        p.row(
            "max landing",
            format!(
                "{}  {}",
                style(format!("{bound}{:.1} m", d.max_landing_distance)).bold().cyan(),
                dim(format!("(sample {})", d.max_landing_distance_sample.unwrap_or(0)))
            ),
        );
        p.row(
            "distance",
            format!(
                "P50 {}{s}P90 {}{s}P99 {}{s}P99.9 {}",
                val(format!("{:.1}", d.landing_distance_p50), "m"),
                val(format!("{:.1}", d.landing_distance_p90), "m"),
                val(format!("{:.1}", d.landing_distance_p99), "m"),
                d.landing_distance_p999.map_or_else(|| dim(P999_NA_SHORT).to_string(), |p| val(format!("{p:.1}"), "m"))
            ),
        );
    }
    p
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn monte_carlo_panel_with_one_landed_sample_has_no_nan_ellipses() {
        let st = sim::dispersion::DescentStats {
            descent: Descent::Ballistic,
            failed: 0,
            not_landed: 0,
            complete: true,
            max_landing_distance_is_lower_bound: false,
            landing_distance_p50: 5.0,
            landing_distance_p90: 5.0,
            landing_distance_p99: 5.0,
            landing_distance_p999: None,
            landing: sim::dispersion::landing_statistics(&[(3.0, 4.0)]),
            max_landing_distance: 5.0,
            max_landing_distance_sample: Some(0),
            apogee_mean: 100.0,
            apogee_std: f64::NAN,
        };
        let sm = sim::dispersion::McSummary { samples: 1, seed: 0, truncate_sigma: None, descents: vec![st] };
        let p = monte_carlo_panel(&sm, Duration::ZERO, 1);
        let text = console::strip_ansi_codes(&ui().render_panel(&p).join("\n")).to_string();
        assert!(text.contains("n/a (needs at least 2 landed samples)"), "{text}");
        assert!(!text.contains("NaN") && !text.contains("nan"), "{text}");
        assert!(text.contains("P99.9") && text.contains(P999_NA_SHORT), "{text}");
    }

    #[test]
    fn config_panel_shows_the_fin_to_body_carry_over_only_when_it_acts() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
        let sample = include_str!("../../../examples/sample.toml");
        let panel = |text: &str| {
            let cfg = Config::from_value(toml::from_str(text).unwrap(), Some(&dir)).unwrap();
            console::strip_ansi_codes(&ui().render_panel(&config_panel(&cfg, &dir.join("sample.toml"), Sub::Aero, None)).join("\n")).to_string()
        };
        let with = sample.replace("mach_min = 0.0\n", "mach_min = 0.0\nfin_body_carryover = \"slender\"\n");
        assert!(!panel(sample).contains("carry-over"));
        let plain = panel(&with);
        assert!(plain.lines().any(|l| l.contains("carry-over") && l.contains("fin lift onto the body: slender")), "{plain}");
        // Without effect on a panel table: not shown.
        assert!(!panel(&with.replace("method = \"barrowman\"", "method = \"panel\"")).contains("carry-over"));
    }

    #[test]
    fn config_panel_shows_integrator_and_attitude() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
        let text = include_str!("../../../examples/sample.toml").replace("integrator = \"rk4\"", "integrator = \"dop853\"\nattitude = \"lie_group\"");
        let cfg = Config::from_value(toml::from_str(&text).unwrap(), Some(&dir)).unwrap();
        let p = config_panel(&cfg, &dir.join("sample.toml"), Sub::Sim, None);
        let lines = ui().render_panel(&p).join("\n");
        let plain = console::strip_ansi_codes(&lines).to_string();
        assert!(plain.contains("dop853") && plain.contains("attitude lie_group") && plain.contains("rtol"), "{plain}");
        assert!(!plain.contains("quasi-steady only"));
        let text = text.replace("integrator = \"dop853\"", "integrator = \"dop853\"\nquasi_steady = true");
        let cfg = Config::from_value(toml::from_str(&text).unwrap(), Some(&dir)).unwrap();
        assert!(cfg.sim.quasi_steady);
        let plain = console::strip_ansi_codes(&ui().render_panel(&config_panel(&cfg, &dir.join("sample.toml"), Sub::Sim, None)).join("\n")).to_string();
        assert!(plain.contains("quasi-steady only"), "{plain}");
        assert!(!plain.contains("thrust-line check"), "{plain}");
        // The thrust-line check appears when it is not the default.
        let off = format!("{text}\n[sim.thrust_line_check]\nenabled = false\n");
        let cfg = Config::from_value(toml::from_str(&off).unwrap(), Some(&dir)).unwrap();
        let plain = console::strip_ansi_codes(&ui().render_panel(&config_panel(&cfg, &dir.join("sample.toml"), Sub::Sim, None)).join("\n")).to_string();
        assert!(plain.lines().any(|l| l.contains("thrust-line check") && l.contains("off")), "{plain}");
        let other = format!("{text}\n[sim.thrust_line_check]\ntilt_deg = 1.0\nwarn_percent = 5.0\n");
        let cfg = Config::from_value(toml::from_str(&other).unwrap(), Some(&dir)).unwrap();
        let plain = console::strip_ansi_codes(&ui().render_panel(&config_panel(&cfg, &dir.join("sample.toml"), Sub::Sim, None)).join("\n")).to_string();
        assert!(plain.lines().any(|l| l.contains("thrust-line check") && l.contains("tilt 1 deg") && l.contains("warn above 5 %")), "{plain}");
        let plain = console::strip_ansi_codes(&ui().render_panel(&config_panel(&cfg, &dir.join("sample.toml"), Sub::Dispersion, None)).join("\n")).to_string();
        assert!(!plain.contains("thrust-line check"), "{plain}"); // Research disturbances are shown for sim and dispersion, also when switched off.
        let research = format!("{text}\n[research]\n[[research.force]]\ndirection = [0, 1, 0]\nx = 1.0\nnewtons = 2\n[research.roll]\nrate = [[0, 1], [1, 1]]\ntime_constant = 0.01\n");
        let cfg = Config::from_value(toml::from_str(&research).unwrap(), Some(&dir)).unwrap();
        for sub in [Sub::Sim, Sub::Dispersion] {
            let plain = console::strip_ansi_codes(&ui().render_panel(&config_panel(&cfg, &dir.join("sample.toml"), sub, None)).join("\n")).to_string();
            assert!(
                plain.lines().any(|l| l.contains("research") && l.contains("1 force") && l.contains("0 moments") && l.contains("roll-rate tracking")),
                "{plain}"
            );
        }
        let off = research.replace("[research]\n", "[research]\nenabled = false\n");
        let cfg = Config::from_value(toml::from_str(&off).unwrap(), Some(&dir)).unwrap();
        let plain = console::strip_ansi_codes(&ui().render_panel(&config_panel(&cfg, &dir.join("sample.toml"), Sub::Sim, None)).join("\n")).to_string();
        assert!(plain.lines().any(|l| l.contains("research") && l.contains("off (enabled = false)")), "{plain}");
    }

    #[test]
    fn dual_deploy_is_shown_in_the_config_and_flight_panels() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
        let text = include_str!("../../../examples/sample.toml").replacen("delay = 1.0", "delay = 1.0\nmain_cd_s = 8.0\nmain_altitude = 300.0", 1);
        let cfg = Config::from_value(toml::from_str(&text).unwrap(), Some(&dir)).unwrap();
        let render = |p: &Panel| console::strip_ansi_codes(&ui().render_panel(p).join("\n")).to_string();
        let plain = render(&config_panel(&cfg, &dir.join("sample.toml"), Sub::Sim, None));
        assert!(plain.contains("main Cd*S 8.00 m2") && plain.contains("deploys at 300 m"), "{plain}");
        assert!(plain.contains("drogue") && plain.contains("main") && plain.contains("m/s"), "{plain}");
        let single = render(&config_panel(
            &Config::from_value(toml::from_str(include_str!("../../../examples/sample.toml")).unwrap(), Some(&dir)).unwrap(),
            &dir.join("sample.toml"),
            Sub::Sim,
            None,
        ));
        assert!(!single.contains("main Cd*S") && !single.contains("drogue"), "{single}");
        let s =
            Summary { main_deploy_time: Some(61.5), main_deploy_altitude: Some(300.2), landing_time: 100.0, ..Summary::failed(Descent::Parachute, 1.0, 0.0) };
        let s = Summary {
            landing_time: 100.0,
            landing_east: 1.0,
            landing_north: 2.0,
            landing_distance: 3.0,
            landing_speed: 5.0,
            landing_lat: 0.0,
            landing_lon: 0.0,
            ..s
        };
        let flight = render(&flight_panel(&s, Descent::Parachute, false));
        assert!(flight.contains("main deploy") && flight.contains("300.2 m") && flight.contains("61.50 s"), "{flight}");
        // The place of the smallest static margin, as in the plain output.
        let m = Summary { min_stability_cal: 1.8, stability_at_rail_exit: 2.0, static_margin_min_t: 3.25, static_margin_min_mach: 0.87, ..s.clone() };
        let flight = render(&flight_panel(&m, Descent::Parachute, false));
        let row = flight.lines().find(|l| l.contains("min margin")).unwrap();
        assert!(row.contains("1.80 cal") && row.contains("at 3.25 s") && row.contains("Mach 0.87"), "{row}");
        assert!(!render(&flight_panel(&s, Descent::Parachute, false)).lines().find(|l| l.contains("min margin")).unwrap().contains("Mach"));
        // Roll resonance: one row with the time and Mach number, none without.
        assert!(!render(&flight_panel(&s, Descent::Parachute, false)).contains("roll resonance"));
        let r = Summary { roll_resonance: Some(sim::RollResonance { t: 0.65, mach: 0.155, frequency: 5.16, crossings: 2 }), ..s.clone() };
        let flight = render(&flight_panel(&r, Descent::Parachute, false));
        let row = flight.lines().find(|l| l.contains("roll resonance")).unwrap();
        assert!(row.contains("5.2 rad/s") && row.contains("at 0.65 s") && row.contains("Mach 0.15, 2x"), "{row}");
    }

    #[test]
    fn table_panel_renders_a_general_table() {
        let meta = aero::table::TableMeta {
            source_hash: String::new(),
            ref_area: 0.01,
            ref_diameter: 0.1,
            length: 1.0,
            machs: vec![0.0, 3.0],
            alphas_deg: vec![0.0, 30.0],
            extrapolation: aero::Extrapolation::Clamp,
            ..Default::default()
        };
        let axi =
            AeroTable::from_fn(meta, |_, a| aero::AeroCoeffs { cn: 3.0 * a.to_radians(), ca_off: 0.4, ca_on: 0.3, xcp: 0.7, cna: 3.0, ..Default::default() });
        let general = axi.to_general(aero::table::angle_axis(30.0, 30.0, 2.0, 10.0), aero::table::angle_axis(30.0, 30.0, 2.0, 10.0));
        assert_eq!(general.kind(), aero::table::TableKind::General);
        let plain = |t: &AeroTable| console::strip_ansi_codes(&ui().render_panel(&table_panel(t, None)).join("\n")).to_string();
        let g = plain(&general);
        assert!(g.contains("0.7000") && g.contains("0.400") && g.contains("0.300"), "{g}");
        // Same preview as the axisymmetric table it was expanded from (CNa within the one-degree finite difference).
        let a = plain(&axi);
        assert!(a.contains("0.7000"), "{a}");
        let (cna, xcp, _, _) = preview(&general, 0.3);
        assert!((cna - 3.0).abs() < 0.05 && (xcp - 0.7).abs() < 1e-6, "{cna} {xcp}");
    }
}
