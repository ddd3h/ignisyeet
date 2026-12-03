// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
pub mod dispersion;
pub mod dop853;
pub mod env;
pub mod flight;
pub mod frame;
pub mod geo;
pub mod integrator;
pub mod lie;
pub mod motor;
pub mod research;
pub mod stepper;
pub mod tableau;
#[cfg(test)]
#[path = "../../../testutil/tmp.rs"]
mod test_tmp;

pub use dispersion::{AeroUncertaintyMode, DispersionConfig, DispersionMode, McResult, McRow, MonteCarloConfig, Perturbation};
pub use env::{AtmosphereConfig, AtmosphereModel, AttitudeKind, Earth, EarthConfig, EarthModel, GravityModel, IntegratorKind, Wind, WindConfig, WindModel};
pub use flight::{
    AeroDraw, AeroScale, Descent, Launch, MachUncertainty, MassProperties, MassState, Recovery, RollResonance, Settings, SimResult, Simulation, Summary,
    ThrustLine,
};
pub use motor::Motor;
pub use research::{Research, ResearchConfig, ResearchRecord};
