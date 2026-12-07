// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Component build-up aerodynamics (Barrowman with the supersonic and drag extensions
//! described in S. Niskanen, "Development of an Open Source model rocket simulation
//! software", 2009 — the basis of OpenRocket).
//!
//! Coordinates: x is measured aft from the nose tip \[m\]. Coefficients use the maximum
//! body cross-section as reference area.

use crate::atmosphere::AtmosphereModel;
use geom::math::hermite;
use geom::{FinSet, Geometry};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AeroOptions {
    pub mach_min: f64,
    pub mach_max: f64,
    pub mach_step: f64,
    pub alpha_max_deg: f64,
    pub alpha_step_deg: f64,
    /// Altitude [m MSL] used for the Reynolds number of the skin-friction model.
    pub reference_altitude: f64,
    /// Atmosphere used for the Reynolds number of the skin-friction model.
    pub atmosphere: AtmosphereModel,
    /// Equivalent sand roughness \[m\].
    pub roughness: f64,
    /// Rounded (true) or sharp (false) fin leading edges.
    pub fin_le_rounded: bool,
    /// Blunt (square) fin trailing edges that produce base drag.
    pub fin_te_square: bool,
    /// Constant drag increment for lugs, buttons, etc.
    pub extra_cd: f64,
    /// Nozzle exit area removed from the base during powered flight [m^2].
    pub nozzle_exit_area: f64,
    /// Lift the fins carry over onto the body at subsonic speeds (`aero.fin_body_carryover`). Left out of the
    /// serialized options, and so of the aero-table cache key, when it is `None` (the default): the key of a
    /// table built without the option is the same as before the option existed.
    #[serde(default, skip_serializing_if = "FinBodyCarryover::is_none")]
    pub fin_body_carryover: FinBodyCarryover,
}

/// How the lift that the fins carry over onto the body enters the component build-up model.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum FinBodyCarryover {
    /// Barrowman's factor `K_fb = 1 + r / (s + r)` on the fins and no lift on the body (the default).
    #[default]
    None,
    /// Subsonic (M <= 0.9): the slender-body factors of NACA Report 1307, `K_W(B)` on the fins
    /// ([`slender_kwb`]) and `K_B(W)` on the body ([`slender_kbw`]), `K_W(B) + K_B(W) = (1 + tau)^2`. The
    /// part on the body acts at the lifting-line position ([`AeroModel::carryover_xcp`]). It fades to zero
    /// through the transonic blend; the supersonic model (M >= 1.5) is unchanged.
    Slender,
}

impl FinBodyCarryover {
    pub fn is_none(&self) -> bool {
        *self == Self::None
    }
}

impl Default for AeroOptions {
    fn default() -> Self {
        Self {
            mach_min: 0.0,
            mach_max: 3.0,
            mach_step: 0.05,
            alpha_max_deg: 90.0,
            alpha_step_deg: 1.0,
            reference_altitude: 0.0,
            atmosphere: AtmosphereModel::default(),
            roughness: 60e-6,
            fin_le_rounded: true,
            fin_te_square: true,
            extra_cd: 0.0,
            nozzle_exit_area: 0.0,
            fin_body_carryover: FinBodyCarryover::None,
        }
    }
}

/// Barrowman normal-force derivative of one body segment and its centre of pressure.
#[derive(Debug, Clone, Copy)]
struct BodyPart {
    cna: f64,
    xcp: f64,
}

pub struct AeroModel {
    pub geom: Geometry,
    pub opt: AeroOptions,
    parts: Vec<BodyPart>,
    /// Sum of body CNa [1/rad], moment sum about the nose [m/rad], second moment [m^2/rad].
    body_s: [f64; 3],
}

const TRANSONIC_LO: f64 = 0.9;
const TRANSONIC_HI: f64 = 1.5;

/// Upper angle of attack \[rad\] of the attached-flow fin theory (Barrowman linear, Busemann cubic).
///
/// Linear fin theory assumes small angles; OpenRocket's fin model (FinSetCalc, after Niskanen 2009) caps the
/// fin angle of attack at a 20° stall angle. 15° keeps a margin below that and
/// keeps the Busemann cubic term a correction (it adds at most about 20 % to the linear term at 15°, at
/// M ≈ 1.2 through the transonic blend) instead of letting it dominate, as it does at large angles where
/// the expansion is no longer valid (the shock detaches once alpha exceeds the maximum wedge deflection,
/// 12° at M = 1.5, 23° at M = 2).
pub const FIN_ALPHA_LINEAR: f64 = 15.0 * PI / 180.0;

/// Compressibility factor `sqrt(|1 - M^2|)` of the fin formulas. The `1e-3` floor keeps the formulas
/// finite at `M = 1`; the user documentation only states the formulas.
fn beta(m: f64) -> f64 {
    (1.0 - m * m).abs().sqrt().max(1e-3)
}

/// Interference factor `K_W(B)` of slender-body theory: the lift of the fins in the presence of the body over
/// the lift of the fins alone (Pitts, Nielsen, Kaattari, NACA Report 1307, 1957, eq. 14). `tau = r / (s + r)`
/// is the body radius over the semi-span measured from the axis.
///
/// `K_W(B) = (2 / pi) [(1 + tau^4) (atan((1/tau - tau) / 2) / 2 + pi / 4) - tau^2 ((1/tau - tau) + 2 atan(tau))] / (1 - tau)^2`
///
/// It rises from 1 at `tau = 0` (no body) to 2 at `tau = 1` (a fin of vanishing span on a wall). Near `tau = 1`
/// the expression is a difference of nearly equal numbers over `(1 - tau)^2`; there its series in `e = 1 - tau`
/// is used, `2 - (2 - 8 / (3 pi)) e + (1/2 - 4 / (3 pi)) e^2 + 2 e^3 / (15 pi) + e^4 / (15 pi)` (the next term is
/// below 1e-11 where it applies).
pub fn slender_kwb(tau: f64) -> f64 {
    if tau <= 1e-9 {
        return 1.0;
    }
    let e = 1.0 - tau;
    if e < 1e-2 {
        let e = e.max(0.0);
        return 2.0 - (2.0 - 8.0 / (3.0 * PI)) * e + (0.5 - 4.0 / (3.0 * PI)) * e * e + 2.0 / (15.0 * PI) * e.powi(3) + e.powi(4) / (15.0 * PI);
    }
    let t = 1.0 / tau - tau;
    let num = (1.0 + tau.powi(4)) * (0.5 * (0.5 * t).atan() + PI / 4.0) - tau * tau * (t + 2.0 * tau.atan());
    2.0 / PI * num / (1.0 - tau).powi(2)
}

/// Interference factor `K_B(W)` of slender-body theory: the lift the fins carry over onto the body over the lift
/// of the fins alone, `(1 + tau)^2 - K_W(B)` (NACA Report 1307 eq. 21). 0 at `tau = 0`, 2 at `tau = 1`.
pub fn slender_kbw(tau: f64) -> f64 {
    (1.0 + tau).powi(2) - slender_kwb(tau)
}

/// Drag coefficient of a finite flat plate normal to the flow, on its planform area.
///
/// Subsonic: 1.2 for plates of aspect ratio 1–5 (Hoerner, Fluid-Dynamic Drag, 1965, ch. 3: 1.17–1.2;
/// the two-dimensional value 2.0 applies only to very long plates). Supersonic: 1.7, within the
/// range 1.6–1.8 of plates and disks normal to supersonic flow (Hoerner 1965); the windward face carries
/// at most the pitot pressure behind the normal shock (pressure coefficient 1.66 at M = 2, 1.76 at M = 3)
/// and the base adds a suction that falls with Mach. C1 Hermite rise between M = 0.8 and 1.2.
pub fn plate_cd(m: f64) -> f64 {
    const SUB: f64 = 1.2;
    const SUP: f64 = 1.7;
    if m <= 0.8 {
        SUB
    } else if m >= 1.2 {
        SUP
    } else {
        hermite(m, 0.8, 1.2, SUB, SUP, 0.0, 0.0)
    }
}

/// Supersonic fin centre of pressure as a fraction of the mean aerodynamic chord, from `ab = A beta`.
///
/// For `A beta >= 1.2` the expression of Fleeman (Tactical Missile Design, 2001), used by Niskanen
/// (2009) for M >= 2: `(A beta - 0.67) / (2 A beta - 1)`, which rises from 0.38 at 1.2 to 0.5 as
/// `A beta -> inf`. It has a pole at `A beta = 0.5` and falls to the quarter chord at `A beta = 0.84`,
/// so it is not used for small `A beta`. There the low-aspect-ratio (slender-wing) limit applies: the
/// loading of a low-aspect-ratio wing does not depend on Mach number (R. T. Jones, "Properties of
/// low-aspect-ratio pointed wings at speeds below and above the speed of sound", NACA Report 835,
/// 1946), so the centre of pressure keeps its subsonic position, the quarter chord, for
/// `A beta <= 0.84`. Between 0.84 and 1.2 a monotone C1 cubic Hermite in `A beta` joins the two
/// (zero slope at 0.84, the slope of the expression at 1.2). The result is continuous in Mach and in
/// the fin geometry and lies in [0.25, 0.5].
pub fn supersonic_fin_cp_fraction(ab: f64) -> f64 {
    const LO: f64 = 0.84;
    const HI: f64 = 1.2;
    let fleeman = |x: f64| (x - 0.67) / (2.0 * x - 1.0);
    if ab <= LO {
        0.25
    } else if ab >= HI {
        fleeman(ab).min(0.5)
    } else {
        let d_hi = 0.34 / (2.0 * HI - 1.0).powi(2);
        hermite(ab, LO, HI, 0.25, fleeman(HI), 0.0, d_hi)
    }
}

/// Bounds of the shape parameter `u = k t_end` of [`crossflow_blend`]. Within them the transition is the
/// pure exponential saturation; beyond them (the attached-flow value close to the crossflow value, or
/// an attached-flow slope near zero) `u` is held and the remaining slope goes into a bump that vanishes
/// at both ends. The sample rocket stays inside (u = 3.7 .. 7.4 over Mach 0 .. 3).
const BLEND_U_MIN: f64 = -20.0;
const BLEND_U_MAX: f64 = 20.0;

/// C1 transition from the attached-flow normal force to the crossflow value, continuous in its parameters.
///
/// `t` is the angle beyond the validity angle, `t_end = T` the span up to 90°, `cn1` and `d0` the value
/// and slope at the validity angle, `cn90` the crossflow value at 90°, `delta = cn90 - cn1`. With
/// `tau = T sin(pi t / (2 T))`, `s = t / T` and the bump `b(t) = t (1 - s)^2` (b = 0 at both ends,
/// b'(0) = 1, b'(T) = 0) it returns
///
/// `cn1 + delta (1 - e^{-u tau / T}) / (1 - e^{-u}) + (d0 - d_e) b(t)`,  `d_e = delta (pi / 2) g(u) / T`,
///
/// with `g(u) = u / (1 - e^{-u})` the slope factor of the exponential term at `t = 0`. For `delta > 0`
/// `u` solves `g(u) = d0 T / (delta pi / 2)`, so that the exponential alone carries the slope `d0` and
/// the bump vanishes; the curve is then monotone (any `u`, positive or negative). `u` is held in
/// [`BLEND_U_MIN`, `BLEND_U_MAX`], and the slope the exponential cannot carry goes into the bump. For
/// `delta <= 0` (the attached-flow value at or above the crossflow value: large-aspect-ratio fins, which
/// stall) the exponential term is replaced by `delta (3 s^2 - 2 s^3)`, which makes the whole expression
/// the cubic Hermite with zero end slope: a bounded overshoot that relaxes to `cn90`.
///
/// Value and slope match at `t = 0`, the value is `cn90` and the slope zero at `t = T`. Both branches
/// tend to `cn1 + d0 b(t)` as `delta -> 0` (the exponential term and `d_e` are bounded multiples of
/// `delta` because `u` is bounded), so the result is continuous in `cn1`, `cn90` and `d0`.
fn crossflow_blend(t: f64, t_end: f64, cn1: f64, d0: f64, cn90: f64) -> f64 {
    let t = t.clamp(0.0, t_end);
    let s = t / t_end;
    let bump = t * (1.0 - s) * (1.0 - s);
    let delta = cn90 - cn1;
    if delta <= 0.0 {
        return cn1 + delta * s * s * (3.0 - 2.0 * s) + d0 * bump;
    }
    // d/dt at t = 0 of the exponential term: delta (pi/2) g(u) / T.
    let r = d0 * t_end / (delta * PI / 2.0);
    let g = |u: f64| if u.abs() < 1e-12 { 1.0 } else { u / -(-u).exp_m1() };
    // g increases from 0 (u -> -inf) through 1 (u = 0) to ~u (u -> +inf).
    let u = if r <= g(BLEND_U_MIN) {
        BLEND_U_MIN
    } else if r >= g(BLEND_U_MAX) {
        BLEND_U_MAX
    } else {
        let (mut lo, mut hi) = (BLEND_U_MIN, BLEND_U_MAX);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if g(mid) < r {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };
    let d_e = delta * (PI / 2.0) * g(u) / t_end;
    let tau = t_end * (PI * t / (2.0 * t_end)).sin();
    let frac = if u.abs() < 1e-12 { tau / t_end } else { (-u * tau / t_end).exp_m1() / (-u).exp_m1() };
    cn1 + delta * frac + (d0 - d_e) * bump
}

impl AeroModel {
    pub fn new(geom: Geometry, opt: AeroOptions) -> Self {
        let aref = geom.ref_area;
        let mut pts = vec![(0.0, 0.0)];
        pts.extend(geom.profile.iter().map(|p| (p.x, p.r)));
        pts.push((geom.length, geom.base_radius));
        let mut parts = Vec::new();
        for w in pts.windows(2) {
            let ((x1, r1), (x2, r2)) = (w[0], w[1]);
            let l = x2 - x1;
            if l <= 0.0 {
                continue;
            }
            let (a1, a2) = (PI * r1 * r1, PI * r2 * r2);
            let da = a2 - a1;
            if da.abs() < 1e-14 {
                continue;
            }
            let vol = PI * l / 3.0 * (r1 * r1 + r1 * r2 + r2 * r2);
            let cna = 2.0 * da / aref;
            let xcp = x1 + (l * a2 - vol) / da;
            parts.push(BodyPart { cna, xcp });
        }
        let body_s = parts.iter().fold([0.0; 3], |s, p| [s[0] + p.cna, s[1] + p.cna * p.xcp, s[2] + p.cna * p.xcp * p.xcp]);
        Self { geom, opt, parts, body_s }
    }

    pub fn body_cna(&self) -> f64 {
        self.body_s[0]
    }

    pub fn body_xcp(&self) -> f64 {
        if self.body_s[0].abs() > 1e-12 {
            self.body_s[1] / self.body_s[0]
        } else {
            0.0
        }
    }

    pub fn body_part_count(&self) -> usize {
        self.parts.len()
    }

    fn fin_count_factor(n: usize) -> f64 {
        let k = match n {
            0..=4 => 1.0,
            5 => 0.948,
            6 => 0.913,
            7 => 0.854,
            8 => 0.81,
            _ => 0.75,
        };
        k * n as f64 / 2.0
    }

    fn fin_scale(&self, f: &FinSet) -> f64 {
        let kfb = 1.0 + f.body_radius / (f.span + f.body_radius);
        kfb * Self::fin_count_factor(f.count)
    }

    /// Fin-set normal force (including body interference) at Mach `m`, angle `a` \[rad\].
    ///
    /// Up to [`FIN_ALPHA_LINEAR`] this is the attached-flow theory of `fin_cn_attached`
    /// (Barrowman linear subsonic, Busemann linear + cubic supersonic). Beyond it the fins are treated as
    /// flat plates in crossflow: the normal force rises monotonically, C1 at the validity angle, to the
    /// flat-plate value at 90°,
    ///
    /// `CN(90°) = k_N C_D,plate(M) A_fin / A_ref`,
    ///
    /// where `k_N` is the Barrowman fin-count factor (N/2 fins effective, the projection of N fins evenly
    /// spaced in roll) and `C_D,plate` the drag coefficient of a flat plate normal to the flow
    /// ([`plate_cd`]). The body-interference factor K_fb is a small-angle potential-flow upwash and is not
    /// applied to the crossflow value. Between the two the curve is the exponential saturation
    ///
    /// `CN = CN_1 + (CN_90 - CN_1) (1 - e^{-k tau}) / (1 - e^{-k T})`,  `tau = T sin(pi t / (2 T))`,
    ///
    /// with `t = alpha - alpha_1`, `T = 90° - alpha_1`; `k` is chosen so that the slope at `alpha_1` equals the
    /// attached-flow slope there, and `tau` makes the slope zero at 90° (flat plate symmetric about 90°).
    /// When `CN_1` approaches or exceeds `CN_90` the curve turns continuously into a cubic Hermite with
    /// a bounded overshoot (see `crossflow_blend`), so the force stays continuous in Mach and geometry.
    /// The resulting shape — a knee above the validity angle levelling off to the crossflow value — follows
    /// the measured normal force of low-aspect-ratio flat plates, which per unit plate area reaches about
    /// 1.0 at 30° and 1.1–1.2 between 45° and 90° (Hoerner, Fluid-Dynamic Drag, 1965, ch. 3; Fluid-Dynamic
    /// Lift, 1985). For the sample fins (4 fins, aspect ratio of an opposing pair 1.3) this model gives 1.05
    /// per unit area at 30° and M = 0.3. Angles above 90° (reverse flow) are mirrored about 90°; the
    /// function is odd in `a`.
    ///
    /// With `fin_body_carryover = Slender` the attached-flow value is the sum of the fin force and of the lift
    /// carried over onto the body ([`fin_parts_attached`](Self::fin_parts_attached)); the value and the slope of
    /// that sum at the validity angle enter the transition, and the crossflow value stays as it is.
    pub fn fin_cn(&self, m: f64, a: f64) -> f64 {
        self.fin_cn_with(self.opt.fin_body_carryover, m, a)
    }

    /// [`fin_cn`](Self::fin_cn) with the interference model `carry` instead of the configured one.
    fn fin_cn_with(&self, carry: FinBodyCarryover, m: f64, a: f64) -> f64 {
        let sign = a.signum();
        let a = a.abs().min(PI);
        let a = if a > PI / 2.0 { PI - a } else { a };
        if a <= FIN_ALPHA_LINEAR {
            return sign * self.fin_cn_attached(carry, m, a);
        }
        let Some(f) = &self.geom.fins else { return 0.0 };
        if f.span <= 0.0 || f.area() <= 0.0 {
            return 0.0;
        }
        let a1 = FIN_ALPHA_LINEAR;
        let cn1 = self.fin_cn_attached(carry, m, a1);
        let h = 1e-5;
        let d0 = (cn1 - self.fin_cn_attached(carry, m, a1 - h)) / h;
        let cn90 = Self::fin_count_factor(f.count) * plate_cd(m) * f.area() / self.geom.ref_area;
        sign * crossflow_blend(a - a1, PI / 2.0 - a1, cn1, d0, cn90)
    }

    /// Attached-flow fin-set normal force (Barrowman / Busemann, valid at small `a`).
    fn fin_cn_attached(&self, carry: FinBodyCarryover, m: f64, a: f64) -> f64 {
        let Some(f) = &self.geom.fins else { return 0.0 };
        if f.span <= 0.0 || f.area() <= 0.0 {
            return 0.0;
        }
        if carry == FinBodyCarryover::Slender {
            let (fins, body) = self.fin_parts_attached(f, m, a);
            return fins + body;
        }
        if m <= TRANSONIC_LO {
            self.fin_cn_sub(f, m, a)
        } else if m >= TRANSONIC_HI {
            self.fin_cn_sup(f, m, a)
        } else {
            let h = 1e-3;
            let (f0, f1) = (self.fin_cn_sub(f, TRANSONIC_LO, a), self.fin_cn_sup(f, TRANSONIC_HI, a));
            let d0 = (f0 - self.fin_cn_sub(f, TRANSONIC_LO - h, a)) / h;
            let d1 = (self.fin_cn_sup(f, TRANSONIC_HI + h, a) - f1) / h;
            hermite(m, TRANSONIC_LO, TRANSONIC_HI, f0, f1, d0, d1)
        }
    }

    /// Attached-flow parts of the fin-set normal force with `fin_body_carryover = Slender`: (the fins in the
    /// presence of the body, the lift carried over onto the body).
    ///
    /// Subsonic (M <= 0.9): `K_W(B) k_N C_N1` and `K_B(W) k_N C_N1`, with the slender-body factors
    /// [`slender_kwb`] and [`slender_kbw`] of `tau = r / (s + r)`, the fin-count factor `k_N` and the
    /// Barrowman force `C_N1` of the fins alone; their sum is `(1 + tau)^2 k_N C_N1`. Supersonic (M >= 1.5):
    /// the unchanged supersonic fin force and 0. In between each part has its own C1 Hermite in Mach, as the
    /// default model has for the sum; the part on the body ends at 0 with zero slope.
    fn fin_parts_attached(&self, f: &FinSet, m: f64, a: f64) -> (f64, f64) {
        if m >= TRANSONIC_HI {
            return (self.fin_cn_sup(f, m, a), 0.0);
        }
        let reach = f.span + f.body_radius;
        let tau = if reach > 0.0 { (f.body_radius / reach).clamp(0.0, 1.0) } else { 0.0 };
        let (kwb, kbw) = (slender_kwb(tau), slender_kbw(tau));
        let alone = |m: f64| Self::fin_count_factor(f.count) * self.fin_cna1_sub(f, m) * a;
        if m <= TRANSONIC_LO {
            let c = alone(m);
            return (kwb * c, kbw * c);
        }
        let h = 1e-3;
        let (c0, f1) = (alone(TRANSONIC_LO), self.fin_cn_sup(f, TRANSONIC_HI, a));
        let d0 = (c0 - alone(TRANSONIC_LO - h)) / h;
        let d1 = (self.fin_cn_sup(f, TRANSONIC_HI + h, a) - f1) / h;
        (hermite(m, TRANSONIC_LO, TRANSONIC_HI, kwb * c0, f1, kwb * d0, d1), hermite(m, TRANSONIC_LO, TRANSONIC_HI, kbw * c0, 0.0, kbw * d0, 0.0))
    }

    /// Subsonic normal-force slope of one fin alone on the reference area (Barrowman's fin formula with the
    /// compressibility factor `beta`), without the fin-count and interference factors.
    fn fin_cna1_sub(&self, f: &FinSet, m: f64) -> f64 {
        let s2 = f.span * f.span;
        let x = beta(m) * s2 / (f.area() * f.midchord_sweep().cos());
        2.0 * PI * s2 / self.geom.ref_area / (1.0 + (1.0 + x * x).sqrt())
    }

    fn fin_cn_sub(&self, f: &FinSet, m: f64, a: f64) -> f64 {
        let cna1 = self.fin_cna1_sub(f, m);
        self.fin_scale(f) * cna1 * a
    }

    /// Where the lift carried over onto the body acts [m aft of the nose tip] with `fin_body_carryover =
    /// Slender`: the lifting line on the quarter-chord line of the fins, continued into the body by its image
    /// (NACA Report 1307, Fig. 15), in the closed form of Barrowman (1967, eq. 3-101),
    ///
    /// `x = x_LE,root + c_r / 4 + (y - r) tan(sweep of the quarter-chord line)`,
    /// `y = [sqrt(s^2 - r^2) acosh(s / r) - s + pi r / 2] / [r acosh(s / r) / sqrt(s^2 - r^2) + s / r - pi / 2]`,
    ///
    /// with `r` the body radius at the fins and `s` the semi-span from the axis. The source gives it for
    /// `beta A >= 4` and reads smaller aspect ratios from a chart that bends it towards the slender-body
    /// position; the chart is not used, the formula is applied to every fin. It does not depend on Mach.
    /// Without fins: 0. On a body of zero radius (no lift is carried over): the root quarter chord.
    pub fn carryover_xcp(&self) -> f64 {
        let Some(f) = &self.geom.fins else { return 0.0 };
        let quarter = f.x_le_root + 0.25 * f.root_chord;
        let (r, s) = (f.body_radius, f.body_radius + f.span);
        if r <= 0.0 || f.span <= 0.0 {
            return quarter;
        }
        let tan_q = (f.sweep + 0.25 * (f.tip_chord - f.root_chord)) / f.span;
        let root = (s * s - r * r).sqrt();
        let ach = (s / r).acosh();
        let y = (root * ach - s + PI / 2.0 * r) / (r / root * ach + s / r - PI / 2.0);
        quarter + (y - r) * tan_q
    }

    // Inlined at every call: the transonic blend calls this with the constant Mach numbers of its upper end, and the
    // compiler then evaluates the `powi` terms of those calls at compile time. `powi` may differ in the last bit between
    // that and the run-time evaluation, so a call that is not inlined would move the last digit of the transonic rows
    // of the default table.
    #[inline(always)]
    fn fin_cn_sup(&self, f: &FinSet, m: f64, a: f64) -> f64 {
        let g = crate::atmosphere::GAMMA;
        let b = beta(m);
        let m2 = m * m;
        let k1 = 2.0 / b;
        let k3 = ((g + 1.0) * m2.powi(4) + (2.0 * g * g - 7.0 * g - 5.0) * m2.powi(3) + 10.0 * (g + 1.0) * m2 * m2 + 8.0) / (6.0 * b.powi(7));
        // Flat-plate Busemann (both surfaces) with a linear-theory tip-loss factor. The expansion in alpha
        // holds only for small angles (attached shock); `fin_cn` uses it up to FIN_ALPHA_LINEAR only.
        let ar = 2.0 * f.span * f.span / f.area();
        let tip = (1.0 - 1.0 / (2.0 * b * ar)).clamp(0.5, 1.0);
        self.fin_scale(f) * f.area() / self.geom.ref_area * (2.0 * k1 * a + 2.0 * k3 * a * a * a) * tip
    }

    /// Fin centre of pressure (distance aft of the nose tip) at Mach `m`.
    ///
    /// Subsonic (M <= 0.5): the quarter chord of the mean aerodynamic chord (Barrowman). Supersonic
    /// (M >= 2): the fraction [`supersonic_fin_cp_fraction`] of the MAC from `A beta`, `A` the aspect
    /// ratio of an opposing fin pair `2 s^2 / A_fin`. In between a C1 Hermite in Mach (Niskanen 2009).
    pub fn fin_xcp(&self, m: f64) -> f64 {
        let Some(f) = &self.geom.fins else { return 0.0 };
        let ar = 2.0 * f.span * f.span / f.area().max(1e-12);
        let sup = |m: f64| supersonic_fin_cp_fraction(ar * beta(m));
        let frac = if m <= 0.5 {
            0.25
        } else if m >= 2.0 {
            sup(m)
        } else {
            let h = 1e-3;
            hermite(m, 0.5, 2.0, 0.25, sup(2.0), 0.0, (sup(2.0 + h) - sup(2.0)) / h)
        };
        f.x_le_root + f.mac_le_offset() + frac * f.mac()
    }

    /// Fin centre of pressure at Mach `m` and angle `a` \[rad\].
    ///
    /// Equal to [`fin_xcp`](Self::fin_xcp) up to [`FIN_ALPHA_LINEAR`]; beyond it the chordwise position
    /// moves with a C1 smoothstep to the planform centroid at 90°, where the crossflow pressure of a flat
    /// plate normal to the flow is symmetric about it. For a trapezoidal fin the centroid lies at half the
    /// mean aerodynamic chord. Above 90° (reverse flow, trailing edge leading) the fraction is mirrored to
    /// `1 - frac(180° - a)`, reaching three quarters of the mean aerodynamic chord at 180° in subsonic flow.
    ///
    /// With `fin_body_carryover = Slender` the position up to the validity angle is that of the sum of the fin
    /// force at [`fin_xcp`](Self::fin_xcp) and of the lift carried over onto the body at
    /// [`carryover_xcp`](Self::carryover_xcp), and the move to the centroid starts from there.
    ///
    /// The reverse-flow branch only fills table rows above 90° (`aero.alpha_max_deg > 90`). The flight
    /// never reads them: the axisymmetric flight model, the six-component lookup and the general-table
    /// expansion fold the total angle to `min(a, 180° - a)`, so tail-first flight uses the nose-first
    /// coefficients (centre of pressure included) mirrored about 90°.
    pub fn fin_xcp_at(&self, m: f64, a: f64) -> f64 {
        let x0 = self.fin_xcp(m);
        let Some(f) = &self.geom.fins else { return x0 };
        let base = f.x_le_root + f.mac_le_offset();
        let mac = f.mac();
        if mac <= 0.0 {
            return x0;
        }
        let a = a.abs().min(PI);
        let (a, rev) = if a > PI / 2.0 { (PI - a, true) } else { (a, false) };
        // With the carry-over the fin force is the sum of two forces at two positions: up to the validity angle it acts
        // where their moments balance, and the move to the centroid starts from that position at the validity angle.
        let x0 = if self.opt.fin_body_carryover == FinBodyCarryover::Slender && f.span > 0.0 && f.area() > 0.0 {
            let (fins, body) = self.fin_parts_attached(f, m, a.clamp(1e-6, FIN_ALPHA_LINEAR));
            if body != 0.0 && fins + body > 0.0 {
                (fins * x0 + body * self.carryover_xcp()) / (fins + body)
            } else {
                x0
            }
        } else {
            x0
        };
        let frac0 = (x0 - base) / mac;
        let frac = if a <= FIN_ALPHA_LINEAR { frac0 } else { hermite(a, FIN_ALPHA_LINEAR, PI / 2.0, frac0, 0.5, 0.0, 0.0) };
        base + if rev { 1.0 - frac } else { frac } * mac
    }

    /// Total normal force coefficient and centre of pressure at Mach `m`, angle `a` \[rad\].
    pub fn normal(&self, m: f64, a: f64) -> (f64, f64) {
        let a = a.max(1e-6);
        let (sa, ca) = a.sin_cos();
        let cn_body = self.body_s[0] * sa * ca;
        let cn_lift = 1.1 * self.geom.planform_area / self.geom.ref_area * sa * sa;
        let cn_fin = self.fin_cn(m, a);
        let xf = self.fin_xcp_at(m, a);
        let cn = cn_body + cn_lift + cn_fin;
        let mom = self.body_s[1] * sa * ca + cn_lift * self.geom.planform_centroid + cn_fin * xf;
        (cn, if cn.abs() > 1e-12 { mom / cn } else { 0.0 })
    }

    /// Normal-force slope at zero angle of attack [1/rad].
    pub fn cna(&self, m: f64) -> f64 {
        let h = 1e-4;
        self.normal(m, h).0 / h
    }

    /// Roll terms of the fin set at Mach `m`: (d Cl / d delta per radian of cant, d Cl / d p_hat).
    ///
    /// Cant forcing (Niskanen 2009): each fin's lift slope acts at the spanwise position of its
    /// mean aerodynamic chord, `Cl_delta = N (y_MAC + r) CNa1 / d`. Roll damping by strip theory:
    /// a strip at radius xi sees the extra angle `p xi / V`, giving
    /// `Clp = -(2 a N / (A d^2)) * integral(xi^2 c(xi) dxi)`. The strip lift slope `a` is the
    /// three-dimensional slope of one fin per unit fin area, `CNa1 A / A_fin`, so that the finite
    /// span (tip loss) is included; the two-dimensional slope would overestimate the damping of
    /// low-aspect-ratio fins several times. A and d are the reference area and diameter.
    pub fn roll_terms(&self, m: f64) -> (f64, f64) {
        let Some(f) = &self.geom.fins else { return (0.0, 0.0) };
        if f.span <= 0.0 || f.area() <= 0.0 || f.count == 0 {
            return (0.0, 0.0);
        }
        let d = 2.0 * self.geom.ref_radius;
        let n = f.count as f64;
        let (cr, ct, s, r) = (f.root_chord, f.tip_chord, f.span, f.body_radius);
        let y_mac = if cr + ct > 0.0 { s / 3.0 * (cr + 2.0 * ct) / (cr + ct) } else { 0.5 * s };
        // integral of xi^2 c(xi) over the span, c linear from cr at xi = r to ct at xi = r + s.
        let k = (ct - cr) / s;
        let prim = |xi: f64| (cr - k * r) * xi.powi(3) / 3.0 + k * xi.powi(4) / 4.0;
        let i2 = prim(r + s) - prim(r);
        // Single-fin normal-force slope (reference area A), blended like `fin_cn`.
        // `CN_alpha` values in this file are finite differences over a small angle (1e-4 rad).
        let a = 1e-4;
        // The lift carried over onto the body gives no roll moment: the slope is that of the default interference model,
        // whatever `fin_body_carryover` says.
        let cna1 = self.fin_cn_with(FinBodyCarryover::None, m, a) / (a * self.fin_scale(f));
        let cl_delta = n * (y_mac + r) * cna1 / d;
        let slope = cna1 * self.geom.ref_area / f.area();
        let clp = -2.0 * slope * n * i2 / (self.geom.ref_area * d * d);
        (cl_delta, clp)
    }

    /// Centre of pressure at zero angle of attack [m aft of the nose tip]: Σ CNa_i x_i / Σ CNa_i of
    /// [`damping_sums`](Self::damping_sums); at the nose tip (0) when the slopes sum to zero (a
    /// finless body closing to a point), as [`body_xcp`](Self::body_xcp).
    pub fn xcp0(&self, m: f64) -> f64 {
        let s = self.damping_sums(m);
        if s[0].abs() > 1e-12 {
            s[1] / s[0]
        } else {
            0.0
        }
    }

    /// Sums Σ CNa_i, Σ CNa_i x_i, Σ CNa_i x_i² used for pitch damping. With `fin_body_carryover = Slender` the
    /// lift carried over onto the body is a term of its own, at [`carryover_xcp`](Self::carryover_xcp).
    pub fn damping_sums(&self, m: f64) -> [f64; 3] {
        let h = 1e-4;
        let xf = self.fin_xcp(m);
        if let (FinBodyCarryover::Slender, Some(f)) = (self.opt.fin_body_carryover, &self.geom.fins) {
            if f.span > 0.0 && f.area() > 0.0 {
                let (fins, body) = self.fin_parts_attached(f, m, h);
                let (cnf, cnb, xb) = (fins / h, body / h, self.carryover_xcp());
                return [self.body_s[0] + cnf + cnb, self.body_s[1] + cnf * xf + cnb * xb, self.body_s[2] + cnf * xf * xf + cnb * xb * xb];
            }
        }
        let cnf = self.fin_cn(m, h) / h;
        [self.body_s[0] + cnf, self.body_s[1] + cnf * xf, self.body_s[2] + cnf * xf * xf]
    }

    /// Lag (apparent-mass) sums `(L0 [m], L1 [m^2])` at Mach `m`: the air mass `(rho S / 2) L0`
    /// carried along by the lateral motion, centred `L1 / L0` aft of the nose tip.
    ///
    /// Slender-body theory (Munk; Nielsen, Missile Aerodynamics, ch. 3 and 5): a cross-section
    /// carries the air mass `rho A(x)` per unit length, `A = pi r^2` on the body and
    /// `A = pi (s^2 - r^2 + r^4 / s^2)` on a wing-body section of semi-span `s` (the same for a
    /// planar and a cruciform set). The section force is `f = -rho D/Dt [A w_c]`,
    /// `D/Dt = d/dt + V d/dx` (x aft), with the local crossflow `w_c = w + q l`, `l = x - x_cg`:
    ///
    /// `D/Dt [A w_c] = A (dw/dt + l dq/dt) + V A' (w + q l) + V A q`.
    ///
    /// * `V A' w`: the static normal force, in the table (body: Barrowman = slender-body `2 dA/S`;
    ///   fins: Barrowman `CNa_f` with body interference instead of the slender-body slope).
    /// * `V A' q l`: the local-incidence strip sum of [`damping_sums`](Self::damping_sums) (fins:
    ///   `CNa_f l_f^2` at the Barrowman fin centre of pressure).
    /// * `A dw/dt` (lag) and `V A q` (convective rotation): neither is in the table or the strip
    ///   sums; both are `A` times a lateral acceleration and are applied by the flight model from
    ///   `L0 = (2/S) int A dx`, `L1 = (2/S) int A x dx`.
    /// * `A l dq/dt` (added inertia): neglected.
    ///
    /// Integrated by parts, the sum of the q terms is `-rho V q [A_e l_e^2 - int A l dx]` and that of
    /// the alpha-dot term `-rho dw/dt int A l dx` (`e` the aft end), so in a pitching motion with
    /// `dw/dt = V q` the total is `-rho V q A_e l_e^2`: `Cmq + Cmalphadot = -2 CNa (l_e / d)^2`.
    ///
    /// Body: `A = pi r^2`, so `L0 = K_B = 2 Vol / S`, `L1 = K_B x_vol` (x_vol the volume centroid).
    /// Fins: [`fin_lag_sums`](Self::fin_lag_sums), the wing-body increment over the fin chord.
    pub fn lag_sums(&self, m: f64) -> (f64, f64) {
        let (vol, moment) = self.body_volume_moment();
        let s = self.geom.ref_area;
        let (fl0, fl1) = self.fin_lag_sums(m);
        if s.is_nan() || s <= 0.0 {
            return (fl0, fl1);
        }
        (2.0 * vol / s + fl0, 2.0 * moment / s + fl1)
    }

    /// Apparent-mass sums of the fins at Mach `m`: the wing-body increment
    /// `A_f(x) = pi (s - r^2 / s)^2` (the wing-body section `pi (s^2 - r^2 + r^4 / s^2)` minus the
    /// body `pi r^2`, `r` the body radius at the fins, `s` the local semi-span) over the planform,
    /// from the most forward leading edge to the most aft trailing edge (root or tip). The
    /// semi-span grows along the leading edge from `r` at the root leading edge to `r + span` at the
    /// tip leading edge and is held there to the end (in slender-body theory a section aft of the
    /// largest span carries the same apparent mass).
    ///
    /// The increment is scaled so that its value at the largest span equals the apparent mass of
    /// the fin normal force the table uses: `(S / 2) CNa_f` with `CNa_f` the Barrowman slope of the
    /// fin set with body interference (slender-body theory: `CNa_f = 2 A_f,max / S`). The lag and
    /// convective terms of the fins are then consistent with their static normal force and strip
    /// damping at every Mach number and fin count (the slender-body slope overestimates the lift of
    /// fins of finite aspect ratio). `L0_f = CNa_f int phi dx`, `L1_f = CNa_f int phi x dx`,
    /// `phi = A_f / A_f,max`.
    ///
    /// With `fin_body_carryover = Slender` `CNa_f` is the sum of the fin slope and of the lift carried over onto
    /// the body. At subsonic speeds that sum is `(1 + tau)^2` times the slope of the fins alone, which is the
    /// ratio of the wing-body increment `pi (s - r^2 / s)^2` to the section of the fins alone `pi (s - r)^2`: the
    /// distribution `phi` over the fin chord then is the slender-body distribution of the whole increment, fins
    /// and body together, so the carried-over lift has no separate position here.
    ///
    /// Not included: the downwash lag of an aft surface in the wake of a forward lifting surface
    /// (Etkin, Dynamics of Flight, ch. 5): a single fin set has no surface ahead of it.
    pub fn fin_lag_sums(&self, m: f64) -> (f64, f64) {
        let Some(f) = &self.geom.fins else { return (0.0, 0.0) };
        if f.span <= 0.0 || f.root_chord <= 0.0 || f.count == 0 {
            return (0.0, 0.0);
        }
        let h = 1e-4;
        let cna_f = self.fin_cn(m, h) / h;
        let r = f.body_radius.max(0.0);
        let a_of = |s: f64| if s > 0.0 { (s - r * r / s).powi(2) } else { 0.0 };
        let a_max = a_of(r + f.span);
        if a_max <= 0.0 {
            return (0.0, 0.0);
        }
        // From the most forward leading edge to the most aft trailing edge of the planform (root or
        // tip: a fin swept by more than its root chord reaches its full span only behind the root).
        let x0 = f.x_le_root.min(f.x_le_root + f.sweep);
        let x1 = (f.x_le_root + f.root_chord).max(f.x_le_root + f.sweep + f.tip_chord);
        let n = 400;
        let dx = (x1 - x0) / n as f64;
        let (mut i0, mut i1) = (0.0, 0.0);
        for i in 0..n {
            let x = x0 + (i as f64 + 0.5) * dx;
            // Largest semi-span reached at or ahead of x (slender-body theory holds it aft of there):
            // along a backward-swept leading edge it grows to the tip; a forward-swept (or
            // unswept) tip leading edge is reached first.
            let grow = if f.sweep > 0.0 { ((x - f.x_le_root) / f.sweep).clamp(0.0, 1.0) } else { 1.0 };
            let phi = a_of(r + f.span * grow) / a_max;
            i0 += phi * dx;
            i1 += phi * x * dx;
        }
        (cna_f * i0, cna_f * i1)
    }

    /// Volume of the body of revolution [m^3] and its first moment about the nose tip [m^4] from
    /// the profile (conical frustums between the profile points, the nose tip at radius 0 and the
    /// base at `base_radius`).
    pub fn body_volume_moment(&self) -> (f64, f64) {
        let g = &self.geom;
        let mut pts = vec![(0.0, 0.0)];
        pts.extend(g.profile.iter().map(|p| (p.x, p.r)));
        pts.push((g.length, g.base_radius));
        let (mut vol, mut mom) = (0.0, 0.0);
        for w in pts.windows(2) {
            let ((x1, r1), (x2, r2)) = (w[0], w[1]);
            let l = x2 - x1;
            if l <= 0.0 {
                continue;
            }
            // Integrals of pi r^2 and pi r^2 (x - x1) over the frustum, r linear in x.
            let v = PI * l / 3.0 * (r1 * r1 + r1 * r2 + r2 * r2);
            let t = PI * l * l / 12.0 * (r1 * r1 + 2.0 * r1 * r2 + 3.0 * r2 * r2);
            vol += v;
            mom += x1 * v + t;
        }
        (vol, mom)
    }

    /// Zero-lift axial (drag) coefficient at Mach `m`.
    pub fn cd0(&self, m: f64, power_on: bool) -> DragBreakdown {
        let g = &self.geom;
        let aref = g.ref_area;
        let atm = self.opt.atmosphere.at(self.opt.reference_altitude);
        // Floor the Reynolds-number Mach so the M = 0 table node stays representative of slow flight.
        let v = m.max(0.05) * atm.sound_speed;
        let re = v * g.length / atm.kinematic_viscosity();
        let cf = skin_friction(re, m, self.opt.roughness / g.length);
        let fineness = g.length / (2.0 * g.ref_radius);
        let mut wet = (1.0 + 1.0 / (2.0 * fineness)) * g.wetted_area_body;
        if let Some(f) = &g.fins {
            let tc = if f.mac() > 0.0 { f.thickness / f.mac() } else { 0.0 };
            wet += (1.0 + 2.0 * tc) * 2.0 * f.count as f64 * f.area();
        }
        let friction = cf * wet / aref;

        let nose = self.nose_pressure_cd(m) * PI * g.nose.base_radius.powi(2) / aref;

        let mut base_area = PI * g.base_radius * g.base_radius;
        if power_on {
            base_area = (base_area - self.opt.nozzle_exit_area).max(0.0);
        }
        let base = base_cd(m) * base_area / aref;

        // Fin edges. The rounded leading edge scales with the thickness of the section; the square trailing edge is the
        // base drag of its aft-facing face, so it scales with the width of that face (`te_thickness`), which for a wedge
        // is about twice the mean thickness.
        let mut fins = 0.0;
        if let Some(f) = &g.fins {
            if self.opt.fin_le_rounded {
                let frontal = f.count as f64 * f.span * f.thickness / aref;
                fins += le_cd(m) * f.le_sweep().cos().powi(2) * frontal;
            }
            fins += self.fin_te_cd(m, f.trailing_edge_thickness());
        }

        let mut boattail = 0.0;
        if let Some(b) = &g.boattail {
            let gamma = b.gamma();
            let k = if b.is_step() {
                1.0
            } else if gamma > 3.0 {
                0.0
            } else {
                (3.0 - gamma) / 2.0
            };
            boattail = k * base_cd(m) * PI * (b.r_fore.powi(2) - b.r_aft.powi(2)) / aref;
        }

        DragBreakdown { friction, nose, base, fins, boattail, extra: self.opt.extra_cd, reynolds: re }
    }

    /// Base drag of the square fin trailing edges at Mach `m` for a trailing-edge face of width `te` \[m\]:
    /// `base_cd(M) n b te / S`. 0 without fins or with `fin_te_square = false` (a tapered edge).
    pub fn fin_te_cd(&self, m: f64, te: f64) -> f64 {
        match &self.geom.fins {
            Some(f) if self.opt.fin_te_square => base_cd(m) * f.count as f64 * f.span * te / self.geom.ref_area,
            _ => 0.0,
        }
    }

    fn nose_pressure_cd(&self, m: f64) -> f64 {
        let n = &self.geom.nose;
        if n.length <= 0.0 || n.base_radius <= 0.0 {
            return 0.0;
        }
        let sj = n.joint_half_angle_deg.to_radians().sin();
        let sub = 0.8 * sj * sj;
        let phi = (n.base_radius / n.length).atan();
        let shape = if n.volume_ratio <= 1.0 / 3.0 { 1.0 } else { (1.0 - 0.4 * (n.volume_ratio - 1.0 / 3.0) / (0.55 - 1.0 / 3.0)).max(0.6) };
        let sup = |m: f64| shape * (2.1 * phi.sin().powi(2) + 0.5 * phi.sin() / (m * m - 1.0).sqrt());
        if m <= 0.8 {
            sub
        } else if m >= 1.3 {
            sup(m)
        } else {
            let h = 1e-3;
            hermite(m, 0.8, 1.3, sub, sup(1.3), 0.0, (sup(1.3 + h) - sup(1.3)) / h)
        }
    }
}

#[derive(Debug, Clone, Copy, Serialize)]
pub struct DragBreakdown {
    pub friction: f64,
    pub nose: f64,
    pub base: f64,
    pub fins: f64,
    pub boattail: f64,
    pub extra: f64,
    pub reynolds: f64,
}

impl DragBreakdown {
    pub fn total(&self) -> f64 {
        self.friction + self.nose + self.base + self.fins + self.boattail + self.extra
    }
}

/// Skin-friction coefficient with roughness limit and compressibility corrections.
pub fn skin_friction(re: f64, m: f64, rel_rough: f64) -> f64 {
    if re < 1e4 {
        return 1.48e-2;
    }
    let turb = 1.0 / (1.50 * re.ln() - 5.6).powi(2);
    let turb = if m < 1.0 { turb * (1.0 - 0.1 * m * m) } else { turb / (1.0 + 0.15 * m * m).powf(0.58) };
    if rel_rough <= 0.0 {
        return turb;
    }
    let rough = 0.032 * rel_rough.powf(0.2);
    let rough = if m < 1.0 { rough * (1.0 - 0.1 * m * m) } else { rough / (1.0 + 0.18 * m * m) };
    turb.max(rough)
}

/// Base drag coefficient (relative to base area).
pub fn base_cd(m: f64) -> f64 {
    if m < 1.0 {
        0.12 + 0.13 * m * m
    } else {
        0.25 / m
    }
}

/// Rounded leading-edge pressure drag (relative to frontal area).
fn le_cd(m: f64) -> f64 {
    if m < 0.9 {
        (1.0 - m * m).powf(-0.417) - 1.0
    } else if m < 1.0 {
        1.0 - 1.785 * (m - 0.9)
    } else {
        1.214 - 0.502 / (m * m) + 0.1095 / m.powi(4)
    }
}

/// Multiplier applied to the zero-lift axial coefficient as a function of angle of attack.
pub fn axial_alpha_factor(a: f64) -> f64 {
    let a = a.abs().min(PI / 2.0);
    let a17 = 17f64.to_radians();
    if a <= a17 {
        hermite(a, 0.0, a17, 1.0, 1.3, 0.0, 0.0)
    } else {
        hermite(a, a17, PI / 2.0, 1.3, 0.0, 0.0, 0.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use geom::sample::SampleRocket;
    use geom::{extract, ExtractOptions};

    fn model() -> (AeroModel, SampleRocket) {
        let rk = SampleRocket::default();
        let g = extract(&rk.mesh(), &ExtractOptions::default()).unwrap();
        (AeroModel::new(g, AeroOptions::default()), rk)
    }

    #[test]
    fn body_cna_is_two() {
        // Nose-plus-cylinder with flat base: slender-body CNa = 2.
        let (m, _) = model();
        assert!((m.body_cna() - 2.0).abs() < 0.02, "body cna {}", m.body_cna());
        // Tangent ogive CP ≈ 0.466 L_nose.
        assert!((m.body_xcp() - 0.466 * 0.30).abs() < 0.01, "body xcp {}", m.body_xcp());
    }

    #[test]
    fn matches_hand_barrowman() {
        let (m, rk) = model();
        // Hand calculation of the classic Barrowman equations for the nominal geometry.
        let (a, b, s, sw, d) = (rk.root_chord, rk.tip_chord, rk.span, rk.sweep, 2.0 * rk.radius);
        let lf = (s * s + (sw + b / 2.0 - a / 2.0).powi(2)).sqrt();
        let kfb = 1.0 + (d / 2.0) / (s + d / 2.0);
        let cna_f = kfb * 4.0 * 4.0 * (s / d).powi(2) / (1.0 + (1.0 + (2.0 * lf / (a + b)).powi(2)).sqrt());
        let x_f = (rk.length - a) + sw * (a + 2.0 * b) / (3.0 * (a + b)) + (a + b - a * b / (a + b)) / 6.0;
        let cna_n = 2.0;
        let x_n = 0.466 * rk.nose_length;
        let xcp = (cna_n * x_n + cna_f * x_f) / (cna_n + cna_f);
        let mm = 0.01;
        let cna = m.cna(mm);
        let (_, x) = m.normal(mm, 1e-4);
        assert!((cna - (cna_n + cna_f)).abs() / (cna_n + cna_f) < 0.03, "cna {cna} vs {}", cna_n + cna_f);
        assert!((x - xcp).abs() < 0.015, "xcp {x} vs {xcp}");
    }

    #[test]
    fn continuous_through_transonic() {
        let (m, _) = model();
        let a = 2f64.to_radians();
        let mut prev = m.normal(0.5, a).0;
        let mut prev_cd = m.cd0(0.5, false).total();
        let mut mach = 0.5;
        while mach < 2.5 {
            mach += 0.005;
            let cn = m.normal(mach, a).0;
            let cd = m.cd0(mach, false).total();
            assert!((cn - prev).abs() < 0.02 * prev.abs().max(0.1), "CN jump at M={mach}: {prev} -> {cn}");
            assert!((cd - prev_cd).abs() < 0.03 * prev_cd.max(0.1), "CD jump at M={mach}: {prev_cd} -> {cd}");
            prev = cn;
            prev_cd = cd;
        }
    }

    #[test]
    fn drag_is_plausible() {
        let (m, _) = model();
        let cd_sub = m.cd0(0.3, false).total();
        let cd_trans = m.cd0(1.1, false).total();
        assert!(cd_sub > 0.25 && cd_sub < 0.7, "subsonic CD {cd_sub}");
        assert!(cd_trans > cd_sub, "transonic rise {cd_trans}");
    }

    #[test]
    fn alpha_factor_shape() {
        assert!((axial_alpha_factor(0.0) - 1.0).abs() < 1e-12);
        assert!((axial_alpha_factor(17f64.to_radians()) - 1.3).abs() < 1e-12);
        assert!(axial_alpha_factor(PI / 2.0).abs() < 1e-12);
    }

    #[test]
    fn fin_normal_force_is_bounded_at_large_alpha() {
        let (m, _) = model();
        let f = m.geom.fins.clone().unwrap();
        for i in 0..=60 {
            let mach = 0.05 * i as f64;
            let cn90 = m.fin_cn(mach, PI / 2.0);
            // Flat-plate crossflow: k_N C_D,plate A_fin / A_ref, C_D,plate 1.2 subsonic .. 1.7 supersonic.
            let expect = AeroModel::fin_count_factor(f.count) * plate_cd(mach) * f.area() / m.geom.ref_area;
            assert!((cn90 - expect).abs() < 1e-9 * expect, "M={mach}: fin CN(90) {cn90} vs {expect}");
            assert!(cn90 > 2.0 * 1.2 * f.area() / m.geom.ref_area - 1e-9 && cn90 < 2.0 * 1.7 * f.area() / m.geom.ref_area + 1e-9);
            // Monotone non-decreasing from 0 to 90 deg, never above the 90 deg value.
            let mut prev = 0.0;
            for k in 1..=900 {
                let a = (0.1 * k as f64).to_radians();
                let cn = m.fin_cn(mach, a);
                assert!(cn >= prev - 1e-12, "M={mach}: fin CN decreases at {} deg: {prev} -> {cn}", 0.1 * k as f64);
                assert!(cn <= cn90 + 1e-12, "M={mach}: fin CN {cn} above its 90 deg value {cn90}");
                prev = cn;
            }
            // Total normal force stays within the crossflow estimate of the whole rocket.
            let (cn_tot, _) = m.normal(mach, PI / 2.0);
            assert!(cn_tot < 30.0, "M={mach}: total CN(90) {cn_tot}");
        }
        // Mirrored above 90 deg and odd in alpha.
        let a = 70f64.to_radians();
        assert!((m.fin_cn(1.2, PI - a) - m.fin_cn(1.2, a)).abs() < 1e-12);
        assert!((m.fin_cn(1.2, -a) + m.fin_cn(1.2, a)).abs() < 1e-12);
    }

    #[test]
    fn small_alpha_fin_normal_force_is_unchanged() {
        let (m, _) = model();
        // CNa of the sample rocket before the large-alpha fin model (body + Barrowman/Busemann fins).
        for (mach, cna) in [(0.3, 11.692), (0.8, 12.239), (1.2, 13.966), (1.5, 14.091), (2.0, 11.193), (3.0, 8.230)] {
            assert!((m.cna(mach) - cna).abs() < 6e-4, "M={mach}: CNa {} vs {cna}", m.cna(mach));
        }
        let f = m.geom.fins.clone().unwrap();
        for i in 0..=60 {
            let mach = 0.05 * i as f64;
            for k in 0..=150 {
                let a = (0.1 * k as f64).to_radians();
                assert_eq!(m.fin_cn(mach, a), m.fin_cn_attached(m.opt.fin_body_carryover, mach, a), "M={mach}, alpha {} deg", 0.1 * k as f64);
                assert_eq!(m.fin_xcp_at(mach, a), m.fin_xcp(mach));
            }
            // Slope at zero: the Barrowman / Busemann linear term.
            let lin = if mach <= TRANSONIC_LO {
                m.fin_cn_sub(&f, mach, 1.0)
            } else if mach >= TRANSONIC_HI {
                m.fin_cn_sup(&f, mach, 1e-6) / 1e-6
            } else {
                continue;
            };
            assert!((m.fin_cn(mach, 1e-6) / 1e-6 - lin).abs() < 1e-6 * lin, "M={mach}");
        }
    }

    #[test]
    fn fin_normal_force_is_c1_in_alpha_and_continuous_in_mach() {
        let (m, _) = model();
        let a1 = FIN_ALPHA_LINEAR;
        let h = 1e-6;
        for i in 0..=60 {
            let mach = 0.05 * i as f64;
            // Value and slope match at the validity angle.
            let (l, r) = (m.fin_cn(mach, a1 - h), m.fin_cn(mach, a1 + h));
            let c = m.fin_cn(mach, a1);
            let (dl, dr) = ((c - l) / h, (r - c) / h);
            assert!((r - l).abs() < 1e-4 * c, "M={mach}: jump at the validity angle");
            assert!((dl - dr).abs() < 1e-3 * dl, "M={mach}: slope {dl} -> {dr} at the validity angle");
            // Zero slope at 90 deg (C1 with the mirrored branch).
            let d90 = (m.fin_cn(mach, PI / 2.0) - m.fin_cn(mach, PI / 2.0 - h)) / h;
            assert!(d90.abs() < 1e-3, "M={mach}: slope at 90 deg {d90}");
            let (xl, xr) = (m.fin_xcp_at(mach, a1 - h), m.fin_xcp_at(mach, a1 + h));
            assert!((xl - xr).abs() < 1e-6);
        }
        for deg in [20.0f64, 30.0, 45.0, 60.0, 90.0] {
            let a = deg.to_radians();
            let mut prev = m.fin_cn(0.0, a);
            let mut prev_x = m.fin_xcp_at(0.0, a);
            let mut mach = 0.0;
            while mach < 3.0 {
                mach += 0.002;
                let cn = m.fin_cn(mach, a);
                let x = m.fin_xcp_at(mach, a);
                assert!((cn - prev).abs() < 0.01 * prev, "alpha {deg} deg: fin CN jump at M={mach}: {prev} -> {cn}");
                assert!((x - prev_x).abs() < 1e-3, "alpha {deg} deg: fin xcp jump at M={mach}");
                prev = cn;
                prev_x = x;
            }
        }
    }

    #[test]
    fn fin_cp_moves_to_the_planform_centroid_at_90_deg() {
        let (m, _) = model();
        let f = m.geom.fins.clone().unwrap();
        let (cr, ct, sw) = (f.root_chord, f.tip_chord, f.sweep);
        // Area centroid of the trapezoid: integral of c(eta) (x_le(eta) + c(eta)/2) over its area.
        let xc = f.x_le_root + (sw * (cr + 2.0 * ct) + cr * cr + cr * ct + ct * ct) / (3.0 * (cr + ct));
        for mach in [0.3, 1.2, 2.0, 3.0] {
            assert!((m.fin_xcp_at(mach, PI / 2.0) - xc).abs() < 1e-12);
            let x180 = m.fin_xcp_at(mach, PI);
            let (base, mac) = (f.x_le_root + f.mac_le_offset(), f.mac());
            let frac0 = (m.fin_xcp(mach) - base) / mac;
            assert!((x180 - (base + (1.0 - frac0) * mac)).abs() < 1e-12, "reverse flow at M={mach}");
        }
    }

    #[test]
    fn crossflow_blend_is_monotone_and_matches_its_ends() {
        let t_end = 75f64.to_radians();
        for &(cn1, d0, cn90) in &[(2.5, 9.7, 4.6), (3.7, 25.0, 6.5), (1.0, 0.5, 6.0), (1.0, 1e-3, 6.0), (1.0, 10.0, 1.5)] {
            assert!((crossflow_blend(0.0, t_end, cn1, d0, cn90) - cn1).abs() < 1e-12);
            assert!((crossflow_blend(t_end, t_end, cn1, d0, cn90) - cn90).abs() < 1e-9);
            let h = 1e-7;
            let s0 = (crossflow_blend(h, t_end, cn1, d0, cn90) - cn1) / h;
            assert!((s0 - d0).abs() < 1e-3 * d0.max(1.0), "slope {s0} vs {d0}");
            let mut prev = cn1;
            for k in 1..=1000 {
                let v = crossflow_blend(t_end * k as f64 / 1000.0, t_end, cn1, d0, cn90);
                assert!(v >= prev - 1e-12 && v <= cn90 + 1e-12, "({cn1}, {d0}, {cn90}) at step {k}: {v}");
                prev = v;
            }
        }
        // Attached value above the crossflow value, or just below it with a steep attached slope
        // (beyond the exponential's range): bounded relaxation to cn90, slope matched at the start.
        for &(cn1, d0, cn90) in &[(6.0, 10.0, 4.0), (1.0, 200.0, 1.01), (1.0, 200.0, 1.0)] {
            let v: Vec<f64> = (0..=100).map(|k| crossflow_blend(t_end * k as f64 / 100.0, t_end, cn1, d0, cn90)).collect();
            assert!((v[100] - cn90).abs() < 1e-12);
            // Bounded by the Hermite bump: cn1 + |delta| + d0 * max b = cn1 + |delta| + d0 * 4 T / 27.
            assert!(v.iter().all(|x| x.is_finite() && *x <= cn1.max(cn90) + d0 * 4.0 * t_end / 27.0 + 1e-9), "({cn1}, {d0}, {cn90})");
            let h = 1e-7;
            let s0 = (crossflow_blend(h, t_end, cn1, d0, cn90) - cn1) / h;
            assert!((s0 - d0).abs() < 1e-4 * d0, "slope {s0} vs {d0}");
        }
    }

    #[test]
    fn sample_rocket_stays_in_the_exponential_regime_of_the_crossflow_blend() {
        // The sample's fin force beyond the validity angle is the pure exponential saturation (no bump).
        let (m, _) = model();
        let f = m.geom.fins.clone().unwrap();
        let g = |u: f64| u / -(-u).exp_m1();
        let t_end = PI / 2.0 - FIN_ALPHA_LINEAR;
        for i in 0..=150 {
            let mach = 0.02 * i as f64;
            let cn1 = m.fin_cn_attached(m.opt.fin_body_carryover, mach, FIN_ALPHA_LINEAR);
            let d0 = (cn1 - m.fin_cn_attached(m.opt.fin_body_carryover, mach, FIN_ALPHA_LINEAR - 1e-5)) / 1e-5;
            let cn90 = AeroModel::fin_count_factor(f.count) * plate_cd(mach) * f.area() / m.geom.ref_area;
            let r = d0 * t_end / ((cn90 - cn1) * PI / 2.0);
            assert!(cn90 > cn1 && r > g(BLEND_U_MIN) && r < g(BLEND_U_MAX), "M={mach}: r = {r}");
        }
    }

    #[test]
    fn roll_terms_signs_and_scaling() {
        let g = extract(&SampleRocket::default().mesh(), &ExtractOptions::default()).unwrap();
        let m4 = AeroModel::new(g.clone(), AeroOptions::default());
        let (cd, cp) = m4.roll_terms(0.8);
        assert!(cd > 0.0, "positive cant gives a positive roll moment");
        assert!(cp < 0.0, "roll damping opposes the roll rate");
        let mut g3 = g.clone();
        g3.fins.as_mut().unwrap().count = 3;
        let m3 = AeroModel::new(g3, AeroOptions::default());
        assert!((m3.roll_terms(0.8).1 / cp - 0.75).abs() < 1e-12, "damping is proportional to the fin count");
        // Strip theory with the fin's own lift slope: Clp = -2 (CNa1 A / A_fin) N I2 / (A d^2).
        let f = g.fins.as_ref().unwrap();
        let (cr, ct, s, r) = (f.root_chord, f.tip_chord, f.span, f.body_radius);
        let n = 20000;
        let i2: f64 = (0..n)
            .map(|i| {
                let xi = r + (i as f64 + 0.5) * s / n as f64;
                xi * xi * (cr + (ct - cr) * (xi - r) / s) * s / n as f64
            })
            .sum();
        let d = 2.0 * g.ref_radius;
        let cna1 = m4.fin_cn(0.8, 1e-4) / (1e-4 * m4.fin_scale(f));
        let expect = -2.0 * cna1 / f.area() * 4.0 * i2 / (d * d);
        assert!((cp / expect - 1.0).abs() < 1e-6);
        // Continuous through the transonic blend.
        let (a, b) = (m4.roll_terms(0.899).1, m4.roll_terms(0.901).1);
        assert!((a - b).abs() < 1e-2 * a.abs());
    }

    #[test]
    fn lag_sums_of_an_ogive_cylinder_and_a_cone() {
        // Tangent ogive (0.30 m) on a cylinder of radius 0.05 m, 1.5 m long: apparent mass of the
        // volume, K_B = 2 Vol / S. The 72-facet mesh has the area of a polygon, (72 / 2pi) sin(2pi / 72)
        // = 0.99873 of the circle.
        let (m, rk) = model();
        let (r, ln, l) = (rk.radius, rk.nose_length, rk.length);
        let rho = (r * r + ln * ln) / (2.0 * r);
        let v_nose = PI * (ln * rho * rho - ln.powi(3) / 3.0 - (rho - r) * rho * rho * (ln / rho).asin());
        let v_cyl = PI * r * r * (l - ln);
        let vol = v_nose + v_cyl;
        let (vm, _) = m.body_volume_moment();
        assert!((vm / vol - 1.0).abs() < 0.01, "volume {vm} vs {vol}");
        let (l0b, l1b) = (m.lag_sums(0.5).0 - m.fin_lag_sums(0.5).0, m.lag_sums(0.5).1 - m.fin_lag_sums(0.5).1);
        let s = m.geom.ref_area;
        assert!((l0b - 2.0 * vm / s).abs() < 1e-12);
        let (l0, l1) = (l0b, l1b);
        // Centroid: the nose part of the ogive and the cylinder about the nose tip (nose centroid by quadrature).
        let n = 20000;
        let nose_mom: f64 = (0..n)
            .map(|i| {
                let x = (i as f64 + 0.5) * ln / n as f64;
                x * PI * rk.nose_radius(x).powi(2) * ln / n as f64
            })
            .sum();
        let x_vol = (nose_mom + v_cyl * 0.5 * (ln + l)) / vol;
        assert!((l1 / l0 - x_vol).abs() < 0.005 * l, "x_vol {} vs {x_vol}", l1 / l0);
        // Without fins the sums are those of the body volume alone.
        let mut finless = m.geom.clone();
        finless.fins = None;
        let finless = AeroModel::new(finless, AeroOptions::default());
        assert_eq!(finless.fin_lag_sums(0.5), (0.0, 0.0));
        assert!((finless.lag_sums(0.5).0 - 2.0 * vm / s).abs() < 1e-12);
        // A cone: centroid 3 L / 4 from the tip, volume pi R^2 L / 3 (exact for the frustum sum).
        let mut g = m.geom.clone();
        let (cl, cr) = (0.8, 0.06);
        g.profile = (1..=40).map(|i| geom::extract::ProfilePoint { x: cl * i as f64 / 40.0, r: cr * i as f64 / 40.0, fin_span: 0.0 }).collect();
        g.length = cl;
        g.base_radius = cr;
        g.fins = None;
        let cone = AeroModel::new(g, AeroOptions::default());
        let (l0, l1) = cone.lag_sums(1.2);
        assert!((l1 / l0 - 0.75 * cl).abs() < 1e-12, "cone centroid {}", l1 / l0);
        assert!((l0 * cone.geom.ref_area / 2.0 - PI * cr * cr * cl / 3.0).abs() < 1e-12);
    }

    #[test]
    fn fin_apparent_mass_follows_the_wing_body_section_and_the_fin_normal_force() {
        // Sample fins: root chord 0.20 m from 1.30 m, tip leading edge 0.08 m aft, span 0.10 m on r = 0.05 m.
        let (m, _) = model();
        let f = m.geom.fins.clone().unwrap();
        let cna_f = m.fin_cn(0.5, 1e-4) / 1e-4;
        let (l0, l1) = m.fin_lag_sums(0.5);
        // Independent quadrature of the wing-body increment pi (s - r^2/s)^2 normalised to (S/2) CNa_f.
        let r = f.body_radius;
        let am = |s: f64| (s - r * r / s).powi(2);
        let n = 100_000;
        let (mut i0, mut i1) = (0.0, 0.0);
        for i in 0..n {
            let x = f.x_le_root + (i as f64 + 0.5) * f.root_chord / n as f64;
            let s = r + f.span * ((x - f.x_le_root) / f.sweep).min(1.0);
            let w = am(s) / am(r + f.span) * f.root_chord / n as f64;
            i0 += w;
            i1 += w * x;
        }
        assert!((l0 / (cna_f * i0) - 1.0).abs() < 1e-4 && (l1 / (cna_f * i1) - 1.0).abs() < 1e-4, "{l0} {l1}");
        // The centroid lies inside the fin chord, aft of the half chord (the span grows along the leading edge).
        let xc = l1 / l0;
        assert!(xc > f.x_le_root + 0.5 * f.root_chord && xc < f.x_le_root + f.root_chord, "{xc}");
        // Proportional to the fin normal-force slope (Mach, fin count).
        let (l0s, _) = m.fin_lag_sums(2.0);
        assert!((l0s / l0 - (m.fin_cn(2.0, 1e-4) / m.fin_cn(0.5, 1e-4))).abs() < 1e-9);
    }

    #[test]
    fn fin_apparent_mass_of_a_fin_swept_beyond_its_root_chord_reaches_the_full_span() {
        // Root chord 0.20 m, tip leading edge 0.30 m aft of the root leading edge, tip chord 0.10 m:
        // the full span is reached behind the root trailing edge, the planform ends at the tip
        // trailing edge 0.40 m aft of the root leading edge.
        let (m0, _) = model();
        let mut g = m0.geom.clone();
        let f = g.fins.as_mut().unwrap();
        (f.root_chord, f.tip_chord, f.sweep, f.x_le_root) = (0.20, 0.10, 0.30, 1.10);
        let m = AeroModel::new(g, AeroOptions::default());
        let f = m.geom.fins.clone().unwrap();
        let r = f.body_radius;
        let am = |s: f64| (s - r * r / s).powi(2);
        let n = 200_000;
        let (x0, x1) = (1.10, 1.50);
        let (mut i0, mut i1) = (0.0, 0.0);
        for i in 0..n {
            let x = x0 + (i as f64 + 0.5) * (x1 - x0) / n as f64;
            let w = am(r + f.span * ((x - x0) / 0.30).min(1.0)) / am(r + f.span) * (x1 - x0) / n as f64;
            i0 += w;
            i1 += w * x;
        }
        let cna_f = m.fin_cn(0.5, 1e-4) / 1e-4;
        let (l0, l1) = m.fin_lag_sums(0.5);
        assert!((l0 / (cna_f * i0) - 1.0).abs() < 1e-4 && (l1 / (cna_f * i1) - 1.0).abs() < 1e-4, "{l0} {l1} vs {} {}", cna_f * i0, cna_f * i1);
        // The full-span stretch (1.40 to 1.50 m) is included: more than the root chord alone gives.
        assert!(i0 > 0.1 && l1 / l0 > 1.35, "{i0} {}", l1 / l0);
    }

    /// Sample body with rectangular fins of span `span` and chord `chord` on a body of radius 0.05 m.
    fn rect_fins(span: f64, chord: f64) -> AeroModel {
        let mut g = extract(&SampleRocket::default().mesh(), &ExtractOptions::default()).unwrap();
        let f = g.fins.as_mut().unwrap();
        (f.span, f.root_chord, f.tip_chord, f.sweep, f.body_radius) = (span, chord, chord, 0.0, 0.05);
        AeroModel::new(g, AeroOptions::default())
    }

    #[test]
    fn large_alpha_fin_force_is_continuous_where_the_attached_value_meets_the_crossflow_value() {
        // Rectangular fins (span 0.15 m, chord 0.10 m, body radius 0.05 m): the attached-flow value
        // at the validity angle crosses the crossflow value near Mach 0.59.
        let m = rect_fins(0.15, 0.10);
        let (a1, h) = (FIN_ALPHA_LINEAR, 1e-6);
        let f = m.geom.fins.clone().unwrap();
        let cn90 = |mach: f64| AeroModel::fin_count_factor(f.count) * plate_cd(mach) * f.area() / m.geom.ref_area;
        let gap = |mach: f64| cn90(mach) - m.fin_cn_attached(m.opt.fin_body_carryover, mach, a1);
        let (mut lo, mut hi) = (0.3, 0.9);
        assert!(gap(lo) * gap(hi) < 0.0, "no crossover in [{lo}, {hi}]: {} {}", gap(lo), gap(hi));
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if gap(lo) * gap(mid) <= 0.0 {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        let mc = 0.5 * (lo + hi);
        assert!((mc - 0.590458).abs() < 1e-3, "crossover at Mach {mc}");
        for deg in [20.0f64, 30.0, 40.0, 60.0, 80.0] {
            let a = deg.to_radians();
            let (l, r) = (m.fin_cn(mc - h, a), m.fin_cn(mc + h, a));
            assert!((r - l).abs() < 1e-3 * l.abs(), "alpha {deg} deg: fin CN jumps {l} -> {r} at Mach {mc}");
        }
        // Mach sweep through the crossover: no jump at any angle.
        for deg in [16.0f64, 25.0, 40.0, 55.0, 75.0, 89.0] {
            let a = deg.to_radians();
            let mut mach = 0.3;
            let mut prev = m.fin_cn(mach, a);
            while mach < 0.9 {
                mach += 1e-4;
                let cn = m.fin_cn(mach, a);
                assert!((cn - prev).abs() < 2e-3 * prev.abs(), "alpha {deg} deg: fin CN jump at Mach {mach}: {prev} -> {cn}");
                prev = cn;
            }
        }
    }

    #[test]
    fn crossflow_blend_is_continuous_in_its_parameters() {
        let t_end = 75f64.to_radians();
        // Through cn90 = cn1 (the attached value meeting the crossflow value) and through d0 = 0.
        for &(cn1, d0) in &[(2.0, 5.0), (2.0, 0.3), (1.0, 40.0)] {
            for k in 0..=50 {
                let t = t_end * k as f64 / 50.0;
                let (l, r) = (crossflow_blend(t, t_end, cn1, d0, cn1 - 1e-9), crossflow_blend(t, t_end, cn1, d0, cn1 + 1e-9));
                assert!((l - r).abs() < 1e-6, "({cn1}, {d0}) t = {t}: {l} vs {r}");
            }
        }
        for k in 0..=50 {
            let t = t_end * k as f64 / 50.0;
            let (l, r) = (crossflow_blend(t, t_end, 1.0, -1e-9, 3.0), crossflow_blend(t, t_end, 1.0, 1e-9, 3.0));
            assert!((l - r).abs() < 1e-6, "d0 through 0, t = {t}: {l} vs {r}");
        }
    }

    #[test]
    fn supersonic_fin_cp_is_continuous_for_small_aspect_ratio() {
        // Aspect ratio of an opposing pair 2 s^2 / A = 0.25: AR beta passes 0.5 at Mach sqrt(5).
        let m = rect_fins(0.0125, 0.10);
        let f = m.geom.fins.clone().unwrap();
        assert!((2.0 * f.span * f.span / f.area() - 0.25).abs() < 1e-12);
        let (base, mac) = (f.x_le_root + f.mac_le_offset(), f.mac());
        let frac = |mach: f64| (m.fin_xcp(mach) - base) / mac;
        let mut mach = 0.0;
        let mut prev = frac(mach);
        while mach < 6.0 {
            mach += 1e-3;
            let x = frac(mach);
            assert!((0.25 - 1e-12..=0.5 + 1e-12).contains(&x), "Mach {mach}: CP fraction {x}");
            assert!((x - prev).abs() < 2e-3, "fin CP jumps at Mach {mach}: {prev} -> {x} of the MAC");
            prev = x;
        }
        // The fraction itself: monotone, in [0.25, 0.5], C1 at the joins, Fleeman's value beyond 1.2.
        let mut prev = supersonic_fin_cp_fraction(0.0);
        for k in 1..=10000 {
            let x = supersonic_fin_cp_fraction(k as f64 * 1e-3);
            assert!(x >= prev - 1e-15 && (0.25..=0.5).contains(&x), "A beta {}: {x}", k as f64 * 1e-3);
            prev = x;
        }
        for x0 in [0.84, 1.2] {
            let h = 1e-7;
            let (l, c, r) = (supersonic_fin_cp_fraction(x0 - h), supersonic_fin_cp_fraction(x0), supersonic_fin_cp_fraction(x0 + h));
            assert!(((c - l) / h - (r - c) / h).abs() < 1e-4, "slope jump at A beta = {x0}");
        }
        assert!((supersonic_fin_cp_fraction(2.25) - (2.25 - 0.67) / 3.5).abs() < 1e-15);
        // Other aspect ratios: continuous as well.
        for (span, chord) in [(0.03, 0.10), (0.05, 0.10), (0.15, 0.10)] {
            let m = rect_fins(span, chord);
            let mut prev = m.fin_xcp(0.0);
            let mut mach = 0.0;
            while mach < 6.0 {
                mach += 1e-3;
                let x = m.fin_xcp(mach);
                assert!((x - prev).abs() < 2e-3 * chord, "span {span}: fin CP jumps at Mach {mach}");
                prev = x;
            }
        }
    }

    /// Basic Finner of examples/basic_finner (DREV-TM-9703 Fig. 2: 10 deg cone, 10 cal, four 1 x 1 cal
    /// rectangular fins flush with the base) from its STL. In the supersonic branch the
    /// component build-up model is the linear-theory build-up of Barrowman / Niskanen:
    ///
    /// `CNa = 2 + 2 (4 / beta) (1 - 1 / (2 beta A)) (A_fin / S) (1 + r / (s + r))`
    ///
    /// (slender-body nose, Ackeret slope of two effective fins with the tip-loss of one free tip,
    /// `A = 2 s^2 / A_fin` the aspect ratio of a fin pair, Barrowman's fin-in-body factor). With
    /// r = s = c = 1 cal: 8.71 /rad at Mach 2 and 6.38 at Mach 3. The measured values (Table IX of
    /// DREV-TM-9703) are about 11.4 and 8.8: the model leaves out the supersonic lift of the
    /// cylindrical afterbody, the body carry-over of the fins and the thickness term of the wedge
    /// section (doc/data/validation/basic_finner/cna_decomposition.csv), and the remaining 6-13 %
    /// is beyond linear theory; it is not meant to reach the measurement.
    #[test]
    fn basic_finner_supersonic_cna_is_the_linear_theory_build_up() {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/basic_finner/basic_finner.stl");
        let tris: Vec<geom::stl::Triangle> = geom::stl::read_stl(&path).unwrap().iter().map(|t| t.map(|v| v * 0.001)).collect();
        let opt = ExtractOptions { nose_direction: Some(geom::Vec3::new(-1.0, 0.0, 0.0)), ..Default::default() };
        let m = AeroModel::new(extract(&tris, &opt).unwrap(), AeroOptions::default());
        let (r, s, c) = (0.015, 0.030, 0.030);
        let aref = PI * r * r;
        assert!((m.body_cna() - 2.0).abs() < 0.01, "body {}", m.body_cna());
        for (mach, expect) in [(2.0, 8.71), (3.0, 6.38)] {
            let b = (mach * mach - 1.0f64).sqrt();
            let ar = 2.0 * s * s / (s * c);
            let textbook = 2.0 + 2.0 * (4.0 / b) * (1.0 - 1.0 / (2.0 * b * ar)) * (s * c / aref) * (1.0 + r / (s + r));
            assert!((textbook - expect).abs() < 0.005, "M={mach}: textbook {textbook}");
            let cna = m.cna(mach);
            assert!((cna / textbook - 1.0).abs() < 0.01, "M={mach}: CNa {cna} vs {textbook}");
        }
    }

    fn carry_model() -> AeroModel {
        let g = extract(&SampleRocket::default().mesh(), &ExtractOptions::default()).unwrap();
        AeroModel::new(g, AeroOptions { fin_body_carryover: FinBodyCarryover::Slender, ..Default::default() })
    }

    /// The closed form of `K_W(B)` (Report 1307 eq. 14) is the span loading of slender-body theory on the fins,
    /// `2 alpha sqrt((s + r^2/s)^2 - (y + r^2/y)^2)` between the body and the tip, over that of the fins alone
    /// joined at their roots, `pi (s - r)^2 alpha`. Integrated here by the midpoint rule.
    #[test]
    fn slender_kwb_is_the_integrated_span_loading_on_the_fins() {
        for tau in [0.05, 0.1, 1.0 / 3.0, 0.5, 0.8, 0.95, 0.995] {
            let (r, s) = (tau, 1.0);
            let c = s + r * r / s;
            let n = 20_000;
            let sum: f64 = (0..n)
                .map(|i| {
                    // y = r + (s - r) sin(theta) removes the square-root end at the tip.
                    let th = (i as f64 + 0.5) / n as f64 * PI / 2.0;
                    let y = r + (s - r) * th.sin();
                    2.0 * (c * c - (y + r * r / y).powi(2)).max(0.0).sqrt() * (s - r) * th.cos() * PI / 2.0 / n as f64
                })
                .sum();
            let expect = 2.0 * sum / (PI * (s - r).powi(2));
            assert!((slender_kwb(tau) - expect).abs() < 1e-7, "tau = {tau}: {} vs {expect}", slender_kwb(tau));
            // The sum of the two factors is the slender-body lift of the fin section of the whole combination.
            assert!((slender_kwb(tau) + slender_kbw(tau) - (1.0 + tau).powi(2)).abs() < 1e-14);
        }
        // No body: the fins alone and nothing on the body. Vanishing span: twice the fins alone on each.
        assert_eq!((slender_kwb(0.0), slender_kbw(0.0)), (1.0, 0.0));
        assert_eq!((slender_kwb(1.0), slender_kbw(1.0)), (2.0, 2.0));
        // Continuous where the series near tau = 1 takes over, and at the guard near tau = 0.
        assert!((slender_kwb(0.99 - 1e-9) - slender_kwb(0.99 + 1e-9)).abs() < 1e-8, "{} {}", slender_kwb(0.99 - 1e-9), slender_kwb(0.99 + 1e-9));
        assert!((slender_kwb(2e-9) - 1.0).abs() < 1e-8 && (slender_kwb(1.0 - 1e-9) - 2.0).abs() < 1e-8);
        // Values of the sample rocket (tau = 1/3): Barrowman's factor is 1 + tau = 1.333.
        assert!((slender_kwb(1.0 / 3.0) - 1.2844).abs() < 5e-5 && (slender_kbw(1.0 / 3.0) - 0.4934).abs() < 5e-5);
    }

    #[test]
    fn carry_over_slope_and_position_are_the_hand_formula() {
        let (off, rk) = model();
        let on = carry_model();
        let f = on.geom.fins.clone().unwrap();
        let tau = f.body_radius / (f.span + f.body_radius);
        assert!((tau - 1.0 / 3.0).abs() < 1e-3, "tau {tau}");
        // Lifting-line position (Barrowman 1967 eq. 3-101) from the nominal dimensions: r = 0.05, s = 0.15 m.
        let (r, s) = (rk.radius, rk.radius + rk.span);
        let root = (s * s - r * r).sqrt();
        let ach = (s / r + ((s / r).powi(2) - 1.0).sqrt()).ln();
        let y = (root * ach - s + PI * r / 2.0) / (r * ach / root + s / r - PI / 2.0);
        let tan_q = (rk.sweep + rk.tip_chord / 4.0 - rk.root_chord / 4.0) / rk.span;
        let x_bw = (rk.length - rk.root_chord) + rk.root_chord / 4.0 + (y - r) * tan_q;
        assert!((y / r - 1.7325).abs() < 1e-3, "spanwise position {} radii", y / r);
        assert!((on.carryover_xcp() - x_bw).abs() < 1e-3, "{} vs {x_bw}", on.carryover_xcp());
        let xb = on.carryover_xcp();
        // The position lies on the fin root chord and does not depend on the option or on Mach.
        assert!(xb > f.x_le_root && xb < f.x_le_root + f.root_chord && off.carryover_xcp() == xb);
        for mach in [0.0, 0.3, 0.8, 0.9] {
            // Fins alone (four fins, two effective): the default slope without Barrowman's factor.
            let alone = off.fin_cn(mach, 1e-4) / 1e-4 / (1.0 + tau);
            let (kw, kb) = (slender_kwb(tau), slender_kbw(tau));
            // `cna` is a finite difference over 1e-4 rad and holds the body crossflow term of that angle, with and without the option.
            let expect = off.body_cna() + (1.0 + tau).powi(2) * alone;
            let added = on.cna(mach) - off.cna(mach);
            assert!((added - ((1.0 + tau).powi(2) - (1.0 + tau)) * alone).abs() < 1e-9, "M={mach}: CNa grows by {added}");
            assert!((on.fin_cn(mach, 1e-4) / off.fin_cn(mach, 1e-4) - (1.0 + tau)).abs() < 1e-12, "M={mach}: the fin part grows by 1 + tau");
            // Centre of pressure: the body, the fins at their own centre of pressure and the carried-over lift at x_bw.
            let xf = on.fin_xcp(mach);
            let x0 = (off.body_cna() * off.body_xcp() + kw * alone * xf + kb * alone * xb) / (off.body_cna() + (kw + kb) * alone);
            assert!((on.xcp0(mach) - x0).abs() < 1e-12, "M={mach}: xcp0 {} vs {x0}", on.xcp0(mach));
            assert!(on.xcp0(mach) > off.xcp0(mach), "M={mach}: the centre of pressure moves aft");
            // The table takes xcp0 at alpha = 0 and `normal` from the first angle on: the two agree as alpha -> 0.
            let (cn, x) = on.normal(mach, 1e-6);
            assert!((cn / 1e-6 / expect - 1.0).abs() < 1e-5 && (x - x0).abs() < 1e-5, "M={mach}: normal -> ({}, {x})", cn / 1e-6);
            // Damping sums: each force at its own position.
            let d = on.damping_sums(mach);
            let b2 = off.damping_sums(mach)[2] - off.fin_cn(mach, 1e-4) / 1e-4 * xf * xf;
            assert!((d[0] - expect).abs() < 1e-9 * expect && (d[1] - d[0] * x0).abs() < 1e-9);
            assert!((d[2] - (b2 + kw * alone * xf * xf + kb * alone * xb * xb)).abs() < 1e-9, "M={mach}: second moment {}", d[2]);
            // Apparent mass of the fins: scaled with the whole slope, fins and body (see `fin_lag_sums`).
            assert!((on.fin_lag_sums(mach).0 / off.fin_lag_sums(mach).0 - (1.0 + tau)).abs() < 1e-12);
        }
        // Sample rocket at Mach 0.3: 11.7 without and 14.9 with the carried-over lift; the centre of pressure 0.045 m aft.
        assert!((off.cna(0.3) - 11.7).abs() < 0.15 && (on.cna(0.3) - 14.9).abs() < 0.15, "{} {}", off.cna(0.3), on.cna(0.3));
        assert!((on.xcp0(0.3) - off.xcp0(0.3) - 0.045).abs() < 0.003, "{}", on.xcp0(0.3) - off.xcp0(0.3));
    }

    #[test]
    fn carry_over_fades_through_the_transonic_blend_and_leaves_the_supersonic_model() {
        let (off, _) = model();
        let on = carry_model();
        // At and above Mach 1.5 every quantity is the default one, to the last bit.
        for mach in [1.5, 1.50001, 1.7, 2.0, 3.0, 5.0] {
            for deg in [0.5f64, 2.0, 8.0, 15.0, 15.5, 30.0, 60.0, 90.0, 135.0] {
                let a = deg.to_radians();
                assert_eq!(on.normal(mach, a), off.normal(mach, a), "M={mach}, alpha {deg} deg");
                assert_eq!((on.fin_cn(mach, a), on.fin_xcp_at(mach, a)), (off.fin_cn(mach, a), off.fin_xcp_at(mach, a)));
            }
            assert_eq!(
                (on.cna(mach), on.xcp0(mach), on.damping_sums(mach), on.lag_sums(mach)),
                (off.cna(mach), off.xcp0(mach), off.damping_sums(mach), off.lag_sums(mach))
            );
        }
        // Continuous in Mach, value and slope at both ends of the blend included; between the ends the carried-over part
        // falls monotonically from its subsonic value to zero.
        let f = on.geom.fins.clone().unwrap();
        let part = |mach: f64| on.fin_parts_attached(&f, mach, 1e-4).1 / 1e-4;
        let h = 1e-6;
        for edge in [TRANSONIC_LO, TRANSONIC_HI] {
            let quantities: [&dyn Fn(f64) -> f64; 5] =
                [&|m| on.cna(m), &|m| on.xcp0(m), &|m| on.normal(m, 0.2).0, &|m| on.normal(m, 0.2).1, &|m| on.fin_lag_sums(m).0];
            for q in quantities {
                let (l, c, r) = (q(edge - h), q(edge), q(edge + h));
                assert!((l - c).abs() < 1e-5 && (r - c).abs() < 1e-5, "jump at M={edge}: {l} {c} {r}");
            }
            let (dl, dr) = ((on.cna(edge) - on.cna(edge - 1e-4)) / 1e-4, (on.cna(edge + 1e-4) - on.cna(edge)) / 1e-4);
            assert!((dl - dr).abs() < 2e-2 * dl.abs().max(1.0), "slope of CNa at M={edge}: {dl} -> {dr}");
        }
        assert!(part(0.9) > 3.0 && part(1.5) == 0.0);
        let mut prev = part(0.9);
        let mut mach = 0.9f64;
        while mach < 1.5 {
            mach += 0.002;
            let p = part(mach.min(1.5));
            // The subsonic slope still rises with Mach just above 0.9, so the part peaks shortly after it before it falls.
            assert!(p >= 0.0 && (p <= prev + 1e-12 || mach < 1.0), "M={mach}: {prev} -> {p}");
            assert!((p - prev).abs() < 0.02 * part(0.9), "M={mach}: step {prev} -> {p}");
            prev = p;
        }
        let mut prev = (on.cna(0.0), on.xcp0(0.0));
        let mut mach = 0.0;
        while mach < 3.0 {
            mach += 0.002;
            let now = (on.cna(mach), on.xcp0(mach));
            assert!((now.0 - prev.0).abs() < 0.01 * prev.0 && (now.1 - prev.1).abs() < 1e-3, "M={mach}: {prev:?} -> {now:?}");
            prev = now;
        }
    }

    #[test]
    fn carry_over_is_continuous_at_the_validity_angle_and_ends_at_the_crossflow_value() {
        let (off, _) = model();
        let on = carry_model();
        let (a1, h) = (FIN_ALPHA_LINEAR, 1e-6);
        for i in 0..=60 {
            let mach = 0.05 * i as f64;
            // Fin force (fins and carried-over lift together): value and slope match at the validity angle.
            let (l, c, r) = (on.fin_cn(mach, a1 - h), on.fin_cn(mach, a1), on.fin_cn(mach, a1 + h));
            let (dl, dr) = ((c - l) / h, (r - c) / h);
            assert!((r - l).abs() < 1e-4 * c && (dl - dr).abs() < 1e-3 * dl, "M={mach}: fin force {l} {c} {r}, slope {dl} -> {dr}");
            // Its position, and the total normal force and centre of pressure the table stores.
            assert!((on.fin_xcp_at(mach, a1 - h) - on.fin_xcp_at(mach, a1 + h)).abs() < 1e-6, "M={mach}: fin force position");
            let ((cl, xl), (cr, xr)) = (on.normal(mach, a1 - h), on.normal(mach, a1 + h));
            assert!((cl - cr).abs() < 1e-4 * cl && (xl - xr).abs() < 1e-6, "M={mach}: total ({cl}, {xl}) -> ({cr}, {xr})");
            // Up to the validity angle the position is that of the two forces together.
            let f = on.geom.fins.clone().unwrap();
            for deg in [1.0f64, 7.0, 15.0] {
                let a = deg.to_radians();
                let (fins, body) = on.fin_parts_attached(&f, mach, a);
                let x = (fins * on.fin_xcp(mach) + body * on.carryover_xcp()) / (fins + body);
                assert!((fins + body - on.fin_cn(mach, a)).abs() < 1e-14 && (on.fin_xcp_at(mach, a) - x).abs() < 1e-12, "M={mach}, {deg} deg");
            }
            // 90 deg: the plate value at the planform centroid, as without the option (no interference factor there).
            assert!((on.fin_cn(mach, PI / 2.0) - off.fin_cn(mach, PI / 2.0)).abs() < 1e-9, "M={mach}: crossflow value");
            assert!((on.fin_xcp_at(mach, PI / 2.0) - off.fin_xcp_at(mach, PI / 2.0)).abs() < 1e-12, "M={mach}: centroid");
            let d90 = (on.fin_cn(mach, PI / 2.0) - on.fin_cn(mach, PI / 2.0 - h)) / h;
            assert!(d90.abs() < 1e-3, "M={mach}: slope at 90 deg {d90}");
        }
        // No jump over the whole angle range (1 deg table step), odd in the angle, mirrored above 90 deg.
        for mach in [0.0, 0.3, 0.8, 0.9, 1.1, 1.3] {
            let mut prev = on.normal(mach, 0.5f64.to_radians());
            for k in 1..=180 {
                let now = on.normal(mach, (0.5 + 0.5 * k as f64).to_radians());
                assert!((now.0 - prev.0).abs() < 0.3 && (now.1 - prev.1).abs() < 0.02, "M={mach}, alpha {} deg: {prev:?} -> {now:?}", 0.5 + 0.5 * k as f64);
                prev = now;
            }
            assert_eq!(on.fin_cn(mach, -0.3), -on.fin_cn(mach, 0.3));
            assert!((on.fin_cn(mach, PI - 0.3) - on.fin_cn(mach, 0.3)).abs() < 1e-12);
        }
    }

    #[test]
    fn roll_terms_do_not_change_with_the_carry_over() {
        let (off, _) = model();
        let on = carry_model();
        for i in 0..=150 {
            let mach = 0.02 * i as f64;
            assert_eq!(on.roll_terms(mach), off.roll_terms(mach), "M={mach}");
        }
    }

    #[test]
    fn the_default_is_no_carry_over_and_is_left_out_of_the_serialized_options() {
        assert_eq!(AeroOptions::default().fin_body_carryover, FinBodyCarryover::None);
        // The cache key hashes the serialized options: a default table keeps the key it had before the option existed.
        let v = serde_json::to_value(AeroOptions::default()).unwrap();
        assert!(v.get("fin_body_carryover").is_none(), "{v}");
        let with = serde_json::to_value(AeroOptions { fin_body_carryover: FinBodyCarryover::Slender, ..Default::default() }).unwrap();
        assert_eq!(with["fin_body_carryover"], "slender");
        // Options written without the field (older files) read as "none"; both spellings read back.
        let old: AeroOptions = serde_json::from_value(v).unwrap();
        assert_eq!(old.fin_body_carryover, FinBodyCarryover::None);
        assert_eq!(serde_json::from_value::<AeroOptions>(with).unwrap().fin_body_carryover, FinBodyCarryover::Slender);
        assert_eq!(serde_json::from_value::<FinBodyCarryover>(serde_json::json!("none")).unwrap(), FinBodyCarryover::None);
        // "none" spelled out is the default model.
        let (m, _) = model();
        let spelled = AeroModel::new(m.geom.clone(), AeroOptions { fin_body_carryover: FinBodyCarryover::None, ..Default::default() });
        for mach in [0.0, 0.3, 0.9, 1.2, 2.0] {
            for deg in [0.001f64, 3.0, 15.0, 40.0, 90.0] {
                assert_eq!(spelled.normal(mach, deg.to_radians()), m.normal(mach, deg.to_radians()));
            }
            assert_eq!(
                (spelled.damping_sums(mach), spelled.lag_sums(mach), spelled.roll_terms(mach)),
                (m.damping_sums(mach), m.lag_sums(mach), m.roll_terms(mach))
            );
        }
    }

    #[test]
    fn carry_over_without_a_body_at_the_fins_or_without_fins_changes_nothing() {
        let (m, _) = model();
        let slender = AeroOptions { fin_body_carryover: FinBodyCarryover::Slender, ..Default::default() };
        // Fins on a body of zero radius: K_W(B) = 1 and K_B(W) = 0, the fins alone, which Barrowman's factor 1 gives as well.
        let mut g = m.geom.clone();
        g.fins.as_mut().unwrap().body_radius = 0.0;
        let (off, on) = (AeroModel::new(g.clone(), AeroOptions::default()), AeroModel::new(g, slender.clone()));
        for mach in [0.0, 0.5, 0.9, 1.2] {
            for deg in [0.01f64, 5.0, 15.0, 30.0, 90.0] {
                let (a, b) = (on.normal(mach, deg.to_radians()), off.normal(mach, deg.to_radians()));
                assert!((a.0 - b.0).abs() < 1e-12 && (a.1 - b.1).abs() < 1e-12, "M={mach}, {deg} deg: {a:?} vs {b:?}");
            }
            assert!(on.damping_sums(mach).iter().zip(off.damping_sums(mach)).all(|(a, b)| (a - b).abs() < 1e-9));
        }
        // A finless body: finite and equal to the default.
        let mut g = m.geom.clone();
        g.fins = None;
        let (off, on) = (AeroModel::new(g.clone(), AeroOptions::default()), AeroModel::new(g, slender));
        for mach in [0.3, 1.2] {
            assert_eq!(
                (on.normal(mach, 0.1), on.damping_sums(mach), on.lag_sums(mach), on.roll_terms(mach)),
                (off.normal(mach, 0.1), off.damping_sums(mach), off.lag_sums(mach), off.roll_terms(mach))
            );
        }
        assert_eq!(on.carryover_xcp(), 0.0);
    }
}
