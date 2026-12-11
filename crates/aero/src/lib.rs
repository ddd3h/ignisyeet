// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
pub mod atmosphere;
pub mod calibration;
pub mod model;
pub mod quality;
pub mod table;
#[cfg(test)]
#[path = "../../../testutil/tmp.rs"]
mod test_tmp;
pub mod uncertainty;

pub use model::{AeroModel, AeroOptions, FinBodyCarryover};
pub use table::{AeroCoeffs, AeroTable, Extrapolation};
