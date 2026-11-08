// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Tests of the research disturbances in the flight: the force, moment and roll terms of the equations of motion, the
//! windows and their knots, the record of what each entry did, and that a flight without them does not change.

use super::*;
use crate::research::{Event, Load, LoadFrame, LoadKind, Research, RollTrack, When, Window};

fn window(start: When, start_offset: f64, end: Option<When>, end_offset: f64) -> Window {
    Window { start, start_offset, end, end_offset }
}

const EXIT: When = When::Event(Event::RailExit);

fn force(frame: LoadFrame, dir: Vec3, x: f64, constant: f64, w: Window) -> Load {
    Load {
        name: "force[0]".into(),
        kind: LoadKind::Force { point: Vec3::new(-x, 0.0, 0.0) },
        frame,
        dir,
        constant,
        thrust_factor: 0.0,
        table: Vec::new(),
        decay: 0.0,
        window: w,
    }
}

fn moment(dir: Vec3, constant: f64, w: Window) -> Load {
    Load { name: "moment[0]".into(), kind: LoadKind::Moment, dir, ..force(LoadFrame::Body, Vec3::ZERO, 0.0, constant, w) }
}

/// Change of the derivative (velocity, angular velocity) that the research `r` makes at `(t, s)` in free flight, the
/// step starting at `t` after a rail exit at 0.
fn delta(sim: &Simulation, r: &Research, t: f64, s: &State) -> (Vec3, Vec3) {
    let cx = ctx(sim, false);
    cx.segment.set(sim.motor.segment_after(t));
    cx.research.step_t.set(t);
    cx.research.rail_exit.set(0.0);
    let (d0, _) = sim.deriv(&cx, t, s, Phase::Free);
    let with = Simulation { research: Some(r), ..sim.clone() };
    let (d1, _) = with.deriv(&cx, t, s, Phase::Free);
    (d1.vel - d0.vel, d1.w - d0.w)
}

fn close(a: Vec3, b: Vec3, tol: f64) -> bool {
    (a - b).norm() <= tol * b.norm().max(1.0)
}

#[test]
fn forces_moments_and_the_roll_tracking_enter_the_equations_of_motion() {
    let (table, motor) = sample_parts();
    let mut sim = sample_sim(&table, &motor, 0.0);
    // Without the apparent-mass terms, whose lag moment answers any acceleration of the body.
    sim.aero_scale = AeroScale::quasi_steady();
    let t = 3.0; // after the burn: the mass and the CG are the dry ones
    let ms = sim.mass_at(t);
    let (m, iyy) = (ms.m, ms.inertia.0[1][1]);
    let q = Quat::from_mat(&Mat3::from_cols(Vec3::new(0.6, 0.0, 0.8), Vec3::new(0.0, 1.0, 0.0), Vec3::new(-0.8, 0.0, 0.6)));
    let s = State { pos: Vec3::new(0.0, 0.0, 500.0), vel: Vec3::new(30.0, 0.0, 40.0), q, w: Vec3::new(1.0, 0.2, -0.1) };
    let rot = s.q.to_mat();
    let always = window(When::Event(Event::Ignition), 0.0, None, 0.0);
    // A force through the CG accelerates the body and does not turn it.
    let r = Research { loads: vec![force(LoadFrame::Body, Vec3::new(0.0, 1.0, 0.0), ms.x_cg, 10.0, always)], roll: None };
    let (dv, dw) = delta(&sim, &r, t, &s);
    assert!(close(dv, rot.mul_vec(Vec3::new(0.0, 10.0 / m, 0.0)), 1e-12) && dw == Vec3::ZERO, "{dv:?} {dw:?}");
    // 0.5 m aft of the CG, along +z_b: the moment (-0.5, 0, 0) x (0, 0, 10) = (0, 5, 0) N m.
    let r = Research { loads: vec![force(LoadFrame::Body, Vec3::new(0.0, 0.0, 1.0), ms.x_cg + 0.5, 10.0, always)], roll: None };
    let (dv, dw) = delta(&sim, &r, t, &s);
    assert!(close(dv, rot.mul_vec(Vec3::new(0.0, 0.0, 10.0 / m)), 1e-12), "{dv:?}");
    assert!(close(dw, Vec3::new(0.0, 5.0 / iyy, 0.0), 1e-12), "{dw:?}");
    // Fixed to the launch site: east whatever the attitude.
    let r = Research { loads: vec![force(LoadFrame::Launch, Vec3::new(1.0, 0.0, 0.0), ms.x_cg, 10.0, always)], roll: None };
    let (dv, _) = delta(&sim, &r, t, &s);
    let east = ctx(&sim, false).frame.from_launch_enu(Vec3::new(1.0, 0.0, 0.0));
    assert!(close(dv, east * (10.0 / m), 1e-12), "{dv:?}");
    // A couple turns the body only.
    let r = Research { loads: vec![moment(Vec3::new(0.0, 1.0, 0.0), 3.0, always)], roll: None };
    let (dv, dw) = delta(&sim, &r, t, &s);
    assert!(dv == Vec3::ZERO && close(dw, Vec3::new(0.0, 3.0 / iyy, 0.0), 1e-12), "{dv:?} {dw:?}");
    // A part proportional to the thrust, during the burn.
    let tb = 1.0;
    let mut f = force(LoadFrame::Body, Vec3::new(0.0, 1.0, 0.0), sim.mass_at(tb).x_cg, 0.0, always);
    f.thrust_factor = 0.02;
    let r = Research { loads: vec![f], roll: None };
    let (dv, _) = delta(&sim, &r, tb, &s);
    let mb = sim.mass_at(tb).m;
    assert!(close(dv, rot.mul_vec(Vec3::new(0.0, 0.02 * 800.0 / mb, 0.0)), 1e-12), "{dv:?}");
    // The roll tracking replaces the roll acceleration and leaves pitch and yaw alone.
    let roll = RollTrack { rate: vec![[0.0, 2.0], [10.0, 2.0]], time_constant: 0.1, window: always };
    let r = Research { loads: Vec::new(), roll: Some(roll) };
    let cx = ctx(&sim, false);
    cx.research.step_t.set(t);
    cx.research.rail_exit.set(0.0);
    let with = Simulation { research: Some(&r), ..sim.clone() };
    let (d0, _) = sim.deriv(&cx, t, &s, Phase::Free);
    let (d1, _) = with.deriv(&cx, t, &s, Phase::Free);
    assert!((d1.w.x - (2.0 - 1.0) / 0.1).abs() < 1e-12 && d1.w.y == d0.w.y && d1.w.z == d0.w.z && d1.vel == d0.vel, "{:?}", d1.w);
    // A load whose window holds no step does nothing.
    let later = window(When::Time(5.0), 0.0, None, 0.0);
    let r = Research { loads: vec![moment(Vec3::new(0.0, 1.0, 0.0), 3.0, later)], roll: None };
    assert_eq!(delta(&sim, &r, t, &s), (Vec3::ZERO, Vec3::ZERO));
}

#[test]
fn a_flight_without_research_or_with_an_empty_one_does_not_change() {
    let (table, motor) = sample_parts();
    let sim = sample_sim(&table, &motor, 5.0);
    let base = sim.run(Descent::Parachute, true).unwrap();
    let empty = Research::default();
    let with = Simulation { research: Some(&empty), ..sim.clone() }.run(Descent::Parachute, true).unwrap();
    let key = |r: &SimResult| {
        let s = &r.summary;
        [s.apogee, s.apogee_time, s.landing_east, s.landing_north, s.landing_time, s.max_mach, s.rail_exit_time].map(f64::to_bits)
    };
    assert_eq!(key(&base), key(&with));
    assert_eq!(base.samples.len(), with.samples.len());
    assert!(base.samples.iter().zip(&with.samples).all(|(a, b)| a.east.to_bits() == b.east.to_bits() && a.up.to_bits() == b.up.to_bits()));
    assert!(base.research.is_empty() && with.research.is_empty() && base.evals == with.evals);
}

#[test]
fn windows_end_steps_and_the_record_gives_times_and_impulses() {
    let (table, motor) = sample_parts();
    let mut sim = sample_sim(&table, &motor, 0.0);
    sim.settings.integrator = IntegratorKind::Rk45;
    let plain = sim.run(Descent::Ballistic, false).unwrap().summary;
    let te = plain.rail_exit_time;
    // A side force of 5 N from 0.1 s to 0.3 s after the rail exit, at the nose tip.
    let side = force(LoadFrame::Body, Vec3::new(0.0, 1.0, 0.0), 0.0, 5.0, window(EXIT, 0.1, Some(EXIT), 0.3));
    // A decaying push from the rail exit on (10 N, 0.05 s).
    let mut push = force(LoadFrame::Body, Vec3::new(0.0, 0.0, 1.0), 1.4, 10.0, window(EXIT, 0.0, Some(EXIT), 0.5));
    push.name = "force[1]".into();
    push.decay = 0.05;
    // 1 % of the thrust (800 N to 2 s) from ignition to the burnout: it acts from the rail exit on.
    let mut part =
        force(LoadFrame::Body, Vec3::new(0.0, -1.0, 0.0), 0.85, 0.0, window(When::Event(Event::Ignition), 0.0, Some(When::Event(Event::Burnout)), 0.0));
    part.name = "force[2]".into();
    part.thrust_factor = 0.01;
    let r = Research { loads: vec![side, push, part], roll: None };
    let res = Simulation { research: Some(&r), ..sim.clone() }.run(Descent::Ballistic, false).unwrap();
    assert!((res.summary.rail_exit_time - te).abs() < 1e-12, "the rail is left as before");
    let [a, b, c] = [&res.research[0], &res.research[1], &res.research[2]];
    assert_eq!((a.name.as_str(), b.name.as_str(), c.name.as_str()), ("force[0]", "force[1]", "force[2]"));
    // The steps end on the window edges.
    assert!((a.start_time.unwrap() - (te + 0.1)).abs() < 1e-12 && (a.end_time.unwrap() - (te + 0.3)).abs() < 1e-12, "{a:?}");
    assert!((a.impulse.unwrap() - 1.0).abs() < 1e-9, "{a:?}");
    // The moment of a force at the nose tip about the CG: 5 N times the CG station, within its change in the burn.
    let ang = a.angular_impulse.unwrap();
    assert!((ang - 5.0 * 0.2 * sim.mass_at(te + 0.2).x_cg).abs() < 1e-3 * ang, "{a:?}");
    let decayed = 10.0 * 0.05 * (1.0 - (-10.0f64).exp());
    assert!((b.impulse.unwrap() - decayed).abs() < 1e-4 * decayed, "{b:?} against {decayed}");
    assert!((c.start_time.unwrap() - te).abs() < 1e-12 && (c.end_time.unwrap() - 2.0).abs() < 1e-12, "{c:?}");
    assert!((c.impulse.unwrap() - 8.0 * (2.0 - te)).abs() < 1e-9, "{c:?}");
    // The disturbances move the flight.
    assert!((res.summary.landing_east - plain.landing_east).abs() > 1.0, "{} vs {}", res.summary.landing_east, plain.landing_east);
}

#[test]
fn loads_act_from_the_rail_exit_to_the_deployment_and_the_roll_follows_its_table() {
    let (table, motor) = sample_parts();
    let sim = sample_sim(&table, &motor, 0.0);
    // No end: the free flight ends at the parachute deployment.
    let r = Research {
        loads: vec![moment(Vec3::new(1.0, 0.0, 0.0), 0.01, window(When::Event(Event::Ignition), 0.0, None, 0.0))],
        roll: Some(RollTrack { rate: vec![[0.0, 0.0], [0.5, 6.0], [3.0, 6.0]], time_constant: 0.01, window: window(EXIT, 0.0, None, 0.0) }),
    };
    let res = Simulation { research: Some(&r), ..sim.clone() }.run(Descent::Parachute, true).unwrap();
    let s = &res.summary;
    let (m, roll) = (&res.research[0], &res.research[1]);
    assert!((m.start_time.unwrap() - s.rail_exit_time).abs() < 1e-12, "not on the rail: {m:?}");
    assert!((m.end_time.unwrap() - s.drogue_deploy_time.unwrap()).abs() < 1e-12, "not under the parachute: {m:?}");
    assert_eq!(m.impulse, None);
    assert!(((m.angular_impulse.unwrap()) - 0.01 * (m.end_time.unwrap() - m.start_time.unwrap())).abs() < 1e-9, "{m:?}");
    // The roll tracking acts inside the time range of its table, and the roll rate follows it.
    assert_eq!(roll.name, "roll");
    assert!((roll.start_time.unwrap() - s.rail_exit_time).abs() < 1e-12 && (roll.end_time.unwrap() - (s.rail_exit_time + 3.0)).abs() < 1e-12, "{roll:?}");
    assert!(roll.impulse.is_none() && roll.angular_impulse.is_none());
    let at = |t: f64| res.samples.iter().min_by(|a, b| (a.t - t).abs().total_cmp(&(b.t - t).abs())).unwrap().roll_rate;
    let p = at(s.rail_exit_time + 2.0);
    assert!((p - 6.0).abs() < 0.05, "roll rate {p}");
}
