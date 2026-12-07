// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Tests of the tip-off (`launch.rail_buttons`): the reaction of the rail on the aft button keeps that point on the rail,
//! the angular rate at the rail exit is that of a rigid body turning about the button under gravity, a vertical rail in
//! calm air has no tip-off, and a flight without rail buttons does not change.

use super::*;

/// Body without aerodynamic forces: 10 kg, CG at 1.0 m, I = 2 kg m^2 about the CG.
fn inert_body() -> Body {
    Body { cna: 0.0, xcp: 1.0, damp: [0.0; 3], lag: (0.0, 0.0), cnpa: 0.0, mass: 10.0, x_cg: 1.0, ixx: 0.05, iyy: 2.0 }
}

/// Constant thrust `f` \[N\] for 5 s without propellant mass (the mass and the CG stay those of the body).
fn constant_thrust(f: f64) -> Motor {
    Motor::new("c".into(), 0.05, 0.3, 0.0, vec![(0.0, f), (5.0, f)])
}

fn tip_sim<'a>(table: &'a AeroTable, motor: &'a Motor, elevation_deg: f64, buttons: Option<[f64; 2]>) -> Simulation<'a> {
    let mut sim = base_sim(table, motor, &inert_body(), calm(), AtmosphereModel::default());
    sim.launch.elevation_deg = elevation_deg;
    sim.launch.rail_length = 4.0;
    sim.launch.rail_buttons = buttons;
    sim.settings = Settings { integrator: IntegratorKind::Rk45, rtol: 1e-10, atol: 1e-10, max_time: 2.0, output_interval: 0.01, ..Default::default() };
    sim
}

#[test]
fn the_tip_off_rate_is_that_of_a_body_turning_about_the_aft_button_under_gravity() {
    let b = inert_body();
    let table = table_of(&b);
    let motor = constant_thrust(600.0);
    for (elev, buttons) in [(60.0f64, [0.9, 1.7]), (75.0, [1.2, 1.5]), (85.0, [0.2, 1.9])] {
        let sim = tip_sim(&table, &motor, elev, Some(buttons));
        let r = sim.run(Descent::Ballistic, false).unwrap();
        let tip = r.summary.tip_off.expect("a flight with rail buttons records its tip-off");
        // The reaction N across the rail acts at the button, l aft of the CG. With the nose turned down by the angle th,
        // across the rail m a = N - m g cos(E) - F th (the thrust F follows the body axis) and I th'' = N l, with
        // a = -l th'' (the button stays on the rail): th'' = w0 + k^2 th, w0 = m g cos(E) l / (I + m l^2),
        // k^2 = F l / (I + m l^2). So th' = (w0 / k) sinh(k t), th = (w0 / k^2)(cosh(k t) - 1) and N = I th'' / l.
        // Along the rail the acceleration is F/m - g sin(E).
        let g = sim.earth.flat_gravity(0.0, 0.0).norm();
        let (m, i, l, d, len) = (b.mass, b.iyy, buttons[1] - b.x_cg, buttons[1] - buttons[0], sim.launch.rail_length);
        let (se, ce) = elev.to_radians().sin_cos();
        let a = 600.0 / m - g * se;
        let (t1, t2) = ((2.0 * (len - d) / a).sqrt(), (2.0 * len / a).sqrt());
        let (w0, k) = (m * g * ce * l / (i + m * l * l), (600.0 * l / (i + m * l * l)).sqrt());
        let kt = k * (t2 - t1);
        assert!((tip.forward_exit_time - t1).abs() < 1e-6, "{} {t1}", tip.forward_exit_time);
        assert!((r.summary.rail_exit_time - t2).abs() < 2e-5, "{} {t2}", r.summary.rail_exit_time);
        // What is left out: the turn (a fraction of a degree) changes the gravity arm and the travel by its cosine.
        let (rate, angle, reaction) = ((w0 / k * kt.sinh()).to_degrees(), (w0 / (k * k) * (kt.cosh() - 1.0)).to_degrees(), i * w0 * kt.cosh() / l);
        assert!((tip.rate_deg_s / rate - 1.0).abs() < 1e-4, "elevation {elev}: {} against {rate} deg/s", tip.rate_deg_s);
        assert!((tip.angle_deg / angle - 1.0).abs() < 1e-4, "elevation {elev}: {} against {angle} deg", tip.angle_deg);
        assert!((tip.max_reaction / reaction - 1.0).abs() < 1e-4, "elevation {elev}: {} against {reaction} N", tip.max_reaction);
        assert!(tip.rate_deg_s > 0.1);
    }
}

#[test]
fn the_reaction_keeps_the_aft_button_on_the_rail() {
    // The sample rocket in a crosswind, turning and sliding: the acceleration of the button has no part across the rail.
    let (table, motor) = sample_parts();
    let sim = sample_sim(&table, &motor, 6.0);
    let x_button = 1.4;
    let mut cx = ctx(&sim, false);
    let frame = cx.frame;
    cx.rail = frame.from_launch_enu(sim.launch.rail_dir_enu());
    cx.segment.set(sim.motor.segment_after(0.3));
    let q = sim.initial_attitude(&frame);
    let s = State { pos: frame.origin() + cx.rail * 2.5, vel: cx.rail * 20.0 + Vec3::new(0.02, -0.03, 0.0), q, w: Vec3::new(0.3, 0.2, -0.15) };
    let free = sim.deriv(&cx, 0.3, &s, Phase::Free).0;
    cx.pivot.set(Some(x_button));
    let (held, aux) = sim.deriv(&cx, 0.3, &s, Phase::Free);
    let ms = sim.mass_at(0.3);
    let r = Vec3::new(ms.x_cg - x_button, 0.0, 0.0);
    let rot = s.q.to_mat();
    let point = |d: &State| d.vel + rot.mul_vec(d.w.cross(r) + s.w.cross(s.w.cross(r)));
    let across_part = |a: Vec3| (a - cx.rail * a.dot(cx.rail)).norm();
    assert!(across_part(point(&free)) > 0.1, "the free button accelerates across the rail: {}", across_part(point(&free)));
    assert!(across_part(point(&held)) < 1e-10, "{}", across_part(point(&held)));
    // The reaction is across the rail (no friction), so the acceleration along the rail changes only through the moment.
    assert!(aux.reaction > 1.0);
    let dv = held.vel - free.vel;
    assert!((dv.dot(cx.rail)).abs() < 1e-9 * dv.norm().max(1.0), "{dv:?}");
}

#[test]
fn a_vertical_rail_in_calm_air_has_no_tip_off() {
    let b = inert_body();
    let table = table_of(&b);
    let motor = constant_thrust(600.0);
    let plain = tip_sim(&table, &motor, 90.0, None).run(Descent::Ballistic, false).unwrap().summary;
    let tipped = tip_sim(&table, &motor, 90.0, Some([0.9, 1.7])).run(Descent::Ballistic, false).unwrap().summary;
    let tip = tipped.tip_off.unwrap();
    assert!(tip.rate_deg_s < 1e-9 && tip.angle_deg < 1e-6 && tip.max_reaction < 1e-9, "{tip:?}");
    assert!((tipped.rail_exit_time - plain.rail_exit_time).abs() < 1e-7);
    assert!((tipped.rail_exit_speed - plain.rail_exit_speed).abs() < 1e-6);
    assert!(plain.tip_off.is_none());
}

#[test]
fn the_samples_of_the_tip_off_count_as_on_the_rail_and_the_exit_is_the_aft_button() {
    let (table, motor) = sample_parts();
    let mut sim = sample_sim(&table, &motor, 4.0);
    sim.launch.elevation_deg = 70.0;
    sim.settings.output_interval = 0.002;
    let plain = sim.run(Descent::Ballistic, true).unwrap();
    sim.launch.rail_buttons = Some([0.7, 1.4]);
    let tipped = sim.run(Descent::Ballistic, true).unwrap();
    let tip = tipped.summary.tip_off.unwrap();
    assert!(tip.forward_exit_time < tipped.summary.rail_exit_time);
    // The aft button leaves after the same travel as the rocket without buttons, so the exit hardly moves.
    assert!((tipped.summary.rail_exit_time - plain.summary.rail_exit_time).abs() < 1e-3);
    assert!((tipped.summary.rail_exit_speed - plain.summary.rail_exit_speed).abs() < 0.05);
    for s in &tipped.samples {
        assert_eq!(s.phase == Phase::Rail, s.t < tipped.summary.rail_exit_time - 1e-12, "t = {}", s.t);
    }
    // Gravity turns the nose down about the aft button: the flight is lower and the rocket leaves with a pitch rate.
    assert!(tip.rate_deg_s > 0.5 && tip.angle_deg > 0.0);
    assert!(tipped.summary.apogee < plain.summary.apogee);
}

#[test]
fn rail_buttons_that_do_not_fit_the_rail_are_refused() {
    let b = inert_body();
    let table = table_of(&b);
    let motor = constant_thrust(600.0);
    for buttons in [[1.7, 0.9], [0.9, 0.9], [-0.1, 1.0], [0.0, 4.0], [f64::NAN, 1.0]] {
        let e = tip_sim(&table, &motor, 80.0, Some(buttons)).run(Descent::Ballistic, false).err().expect("refused").to_string();
        assert!(e.contains("[IY-S082]"), "{buttons:?}: {e}");
    }
}

// ---------------------------------------------------------------------------------------------
// Ascent at angles of attack where the table is statically unstable (`Summary::unstable_angle`).

/// Table whose centre of pressure is aft of the CG (0.5 m) below 10 deg and ahead of it above 20 deg.
fn table_unstable_at_large_angles() -> AeroTable {
    let meta = TableMeta {
        ref_area: S,
        ref_diameter: D,
        length: 2.0,
        machs: vec![0.0, 5.0],
        alphas_deg: vec![0.0, 10.0, 20.0, 90.0],
        extrapolation: Extrapolation::Clamp,
        ..Default::default()
    };
    AeroTable::from_fn(meta, |_, a| AeroCoeffs {
        cn: 10.0 * a.to_radians(),
        cna: 10.0,
        xcp: if a <= 10.0 { 1.0 } else { 0.2 },
        damp: [10.0, 10.0, 11.0],
        ..Default::default()
    })
}

fn crosswind_flight(wind: f64) -> Summary {
    let table = table_unstable_at_large_angles();
    let motor = constant_thrust(400.0);
    let b = Body { mass: 10.0, x_cg: 0.5, ..inert_body() };
    let mut sim = base_sim(
        &table,
        &motor,
        &b,
        Wind::from_config(&WindConfig { speed: wind, direction_deg: 90.0, ..Default::default() }).unwrap(),
        AtmosphereModel::default(),
    );
    sim.launch.elevation_deg = 85.0;
    sim.settings = Settings { max_time: 3.0, ..Default::default() };
    sim.run(Descent::Ballistic, false).unwrap().summary
}

#[test]
fn an_ascent_at_angles_where_the_table_is_unstable_is_recorded() {
    // Rail exit at about 13 m/s: a 12 m/s crosswind puts the rocket above 40 deg, where the centre of pressure of this
    // table is ahead of the CG, although the small-angle margin is positive.
    let s = crosswind_flight(12.0);
    let u = s.unstable_angle.expect("the flight starts at an unstable angle of attack");
    assert!(s.stability_at_rail_exit > 0.0, "{}", s.stability_at_rail_exit);
    assert!((u.t - s.rail_exit_time).abs() < 1e-12, "{} {}", u.t, s.rail_exit_time);
    assert!(u.alpha_deg > 20.0 && u.powered && u.duration > 0.0, "{u:?}");
    assert!((u.min_margin_cal - (0.2 - 0.5) / D).abs() < 1e-9, "{u:?}");
    assert!(u.min_margin_alpha_deg > 20.0);
}

#[test]
fn a_flight_at_small_angles_has_no_unstable_angle_record() {
    assert!(crosswind_flight(0.5).unstable_angle.is_none());
}
