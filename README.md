<div align="center">
<img src="doc/IgnisYeet-logo.svg" alt="IgnisYeet logo" width="40%" />

# IgnisYeet

**A rocket simulator that estimates aerodynamics from the rocket's CAD data, flies the rocket in 6 degrees of freedom, and computes the landing dispersion**

[![Site](https://github.com/ddd3h/ignisyeet/actions/workflows/site.yml/badge.svg?branch=main)](https://github.com/ddd3h/ignisyeet/actions/workflows/site.yml)
[![Documentation](https://img.shields.io/badge/docs-www.ddd3h.com%2Fignisyeet-1f6feb?logo=readthedocs&logoColor=white)](https://www.ddd3h.com/ignisyeet/docs/)
[![License: GPL-3.0-or-later](https://img.shields.io/badge/license-GPL--3.0--or--later-blue.svg)](LICENSE)
[![Version](https://img.shields.io/badge/version-0.5.0-informational)](CITATION.cff)

[![Rust](https://img.shields.io/badge/Rust-2021_edition-000000?logo=rust&logoColor=white)](https://www.rust-lang.org/)
[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![uv](https://img.shields.io/badge/uv-supported-DE5FE9?logo=uv&logoColor=white)](https://docs.astral.sh/uv/)
[![Sphinx](https://img.shields.io/badge/docs-Sphinx-0A507A?logo=sphinx&logoColor=white)](https://www.sphinx-doc.org/)
[![Platform](https://img.shields.io/badge/platform-Linux%20%7C%20macOS-FCC624?logo=linux&logoColor=black)](#installation)
[![Google Earth KML](https://img.shields.io/badge/output-KML-4285F4?logo=googleearth&logoColor=white)](#output-files)
[![Citation](https://img.shields.io/badge/cite-CITATION.cff-orange)](CITATION.cff)
</div>

Given the rocket's **CAD data**, mass properties, a motor thrust curve and launch-site conditions, IgnisYeet:

1. extracts the body radius distribution and the fin dimensions from the CAD model;
2. computes the aerodynamic coefficients once on a grid of Mach number and angle of attack (and sideslip for a six-component table) and stores them as a coefficient table;
3. flies the rocket in **6 degrees of freedom**, interpolating the coefficient table;
4. computes the **spread of landing points** with a grid of wind speeds and directions, or with Monte Carlo sampling;
5. plots the results and writes a KML file for Google Earth.

The heavy parts (geometry extraction, coefficient tables, the 6-DoF integration, the parallel dispersion) are written in Rust; plotting is written in Python (matplotlib).

The documentation is in Japanese: <https://www.ddd3h.com/ignisyeet/docs/> (sources in [`doc/`](doc/)); the project page and the R&D reports are at <https://www.ddd3h.com/ignisyeet/> (sources in [`web/`](web/)). It is one book: a quick start, usage, the configuration keys, workflows, the models behind every option, and the verification and validation results, with the error and warning codes in an appendix. The links below point to its main chapters.

## Features

- **Geometry from CAD data**: the rocket is given as a STEP, IGES or BREP file (`rocket.cad`, tessellated before extraction; reading it needs gmsh with its Python module from the CFD tools) or as an STL (`rocket.stl`, for tools that only export meshes). Principal-axis detection, radius distribution, automatic detection of the fins (manual override possible).
- **Aerodynamic models**: Barrowman method, panel method (Morino subsonic, local inclination supersonic), CFD with SU2 (Euler or RANS; surface from the extracted geometry, the STL or a STEP model), and external coefficient tables.
- **Six-component quasi-steady aerodynamics**: damping, apparent mass, Magnus force, induced roll, fin cant, roll-resonance check.
- **6-DoF flight**: flat or rotating Earth, US Standard Atmosphere 1976, constant/power/log/profile winds, RK4, RK45 and DOP853 integrators, ballistic, parachute and dual-deploy descent.
- **Landing dispersion**: wind grid and Monte Carlo with error ellipses and percentiles of the landing distance, and a documented procedure for a keep-out distance.
- **Output**: CSV and JSON files, KML for Google Earth, readable terminal output with progress bars.

Limits and assumptions of the models are listed in the [limitations](https://www.ddd3h.com/ignisyeet/docs/limitations.html) page. The results are model results. Two comparisons are with measurements: the aerodynamic coefficients with the supersonic range data of the Basic Finner ([validation](https://www.ddd3h.com/ignisyeet/docs/validation.html)), and the apogees with six launches of the student rocket club CORE ([IY-TR-2026-02](https://www.ddd3h.com/ignisyeet/research/IY-TR-2026-02/)), where the apogee error is about 4 % (median of the absolute error 3.7 %) for the four rockets other than the two with a HyperTEK motor. All other comparisons are cross-checks between methods or between programs (the ascent of the sample rocket is also compared with OpenRocket and RocketPy).

## What is new in 0.5.0

- Opt-in aerodynamic calibration to a user’s own reference: `ignisyeet calibrate` fits corrections and reports leave-one-Mach-out errors and whether correction is needed. Includes a Basic Finner example; fitted to the reference, not validated.

- **RANS defaults**: RANS cases are solved with the Venkatakrishnan limiter in non-dimensional variables by default; `aero.cfd.limiter` and `aero.cfd.nondimensional` choose others. RANS meshes each Mach number on its own.
- **Geometry terms**: the fin-tip edges of RANS meshes of a CAD model are refined (`aero.cfd.tip_refinement = false` turns it off), and the fin trailing-edge base drag uses the width of the trailing-edge face (`rocket.fin_override.te_thickness`).
- **Convergence and provenance**: every CFD case is classified (converged, unfinished, stalled, limit cycle, diverged, unknown), the table records where each of its nodes comes from, and `sim` and `dispersion` exit with status 3 when the flight relies on nodes of unconverged cases where the aerodynamics matter (at 5 % of the maximum dynamic pressure or more).
- **Numerical uncertainty**: `cfd-gci` (grid convergence index with applicability gates, least-squares uncertainty) and `cfd-uncertainty`, whose table `dispersion.monte_carlo.aero_uncertainty = "table"` reads.
- **Base drag**: the CFD base force is recorded next to the model base drag as an unqualified cross-check, and the model base stays the default; the near wake can be refined on request (`aero.cfd.wake_refinement`).
- **Basic Finner**: a fixed protocol and a scoring script for the comparison with the range data.

What this release establishes is limited: the numerical sensitivity of the RANS tables has been characterized, and the unresolved uncertainties at the fin tips and the base, as well as the discrepancies with the measurements, are documented. The aim of a 1 % agreement with the Basic Finner range data for CNα, Cmα, the centre of pressure and CX0 is not reached for any of these quantities. The measurement uncertainty of that data set alone already prevents demonstrating a 1 % agreement: at two standard deviations it is 3.0 to 11.9 % for CNα, and the probable errors printed as 0 for Cmα and CX0 bound it only to 1.5 %. The full list of changes is in the [release history](https://www.ddd3h.com/ignisyeet/docs/development.html#sec-release-history) and the open uncertainties are in the [limitations](https://www.ddd3h.com/ignisyeet/docs/limitations.html) page (both in Japanese, sources in [`doc/`](doc/)).

## Screenshots

![Completion screen of sim (result panel and output files)](doc/images/readme/screen_sim_result.png)

![Landing dispersion by Monte Carlo](doc/images/readme/dispersion_mc.png)

## Requirements

| Software | Purpose |
|---|---|
| Rust (stable) and `cargo` | Building the main program |
| [uv](https://docs.astral.sh/uv/) and Python 3.10 or later (`venv` and `pip` also work) | Plotting |
| SU2 8.3.0, gmsh (Python API), Open MPI, manifold3d | Only for `aero.method = "cfd"` |

## Installation

One-line installer (Linux x86_64 / aarch64, macOS Intel / Apple Silicon; on Windows use WSL):

```sh
curl -fsSL https://raw.githubusercontent.com/ddd3h/ignisyeet/main/install.sh | bash
```

The installer asks whether you are a **user** or a **developer**, installs only what is missing, and can install the optional CFD tools. The steps, options, environment variables and uninstalling are described in the [installation chapter](https://www.ddd3h.com/ignisyeet/docs/install.html).

To build from source:

```sh
git clone https://github.com/ddd3h/ignisyeet.git
cd ignisyeet
cargo build --release          # produces target/release/ignisyeet
```

## Quick start

Run the pipeline on the bundled sample rocket:

```sh
ignisyeet sim examples/sample.toml        # one flight: trajectory.csv, summary.json
make all                                  # aero, sim, dispersion and plots from a source checkout
make all CONFIG=my/rocket.toml            # your own configuration file
```

The [tutorial](https://www.ddd3h.com/ignisyeet/docs/quickstart.html) walks through the first run. Before the results are used to set a keep-out distance, read the [keep-out procedure](https://www.ddd3h.com/ignisyeet/docs/workflows.html#sec-dispersion-safety).

## Commands

```text
ignisyeet [-q|--quiet] [--no-progress] <command> ...
```

| Command | Description |
|---|---|
| `geom <config>` | Extracts the geometry from the rocket's CAD file or STL (`geometry.json`, `profile.csv`) |
| `aero <config> [--force]` | Builds the aerodynamic coefficient table (reused when the inputs are unchanged) |
| `sim <config> [--descent ballistic\|parachute]` | Flies once with the configured wind (`trajectory.csv`, `summary.json`) |
| `dispersion <config>` | Computes the landing dispersion in parallel (`dispersion.mode`) |
| `report <config> [--out DIR] [--output FILE] [--no-plots]` | Writes one self-contained HTML report (`report.html`) from the result files of the output directory; nothing is recomputed. With `output.html = true` in the configuration, `geom`, `aero`, `sim` and `dispersion` write the same report when they finish |
| `cfd-check <config> [--mesh]` | Checks the CFD tools; `--mesh` also builds the volume mesh and reports its quality |
| `cfd-gci <dir> <dir> <dir>... [--out FILE] [--json FILE]` | Grid convergence index of three or more CFD runs that differ only in `aero.cfd.size_factor`; computed only where its applicability gates hold, otherwise reported as not computed with the failed gate; with four or more runs also the least-squares uncertainty of Eça and Hoekstra (2014), which handles scattered levels |
| `cfd-uncertainty <gci.json> --out FILE` | Writes the aerodynamic uncertainty table `aero_uncertainty.csv` (Mach-dependent standard deviations of the normal force, the axial force and the centre of pressure) from the `--json` output of `cfd-gci` (its preferred uncertainty: the GCI or, with four or more levels, the least-squares uncertainty); used by `dispersion.monte_carlo.aero_uncertainty = "table"` |
| `sample-stl <path>` | Writes the STL of the bundled sample rocket |

The HTML report is one self-contained file (inline SVG, no scripts) with the inputs, geometry, aerodynamics, flight, landing dispersion and warnings:

<p align="center"><img src="doc/figures/report/report_summary.png" width="520" alt="HTML report: summary and inputs"> <img src="doc/figures/report/report_flight.png" width="520" alt="HTML report: flight section"></p>

Every configuration key can be overridden for one run with `--set KEY=VALUE`, and the output directory with `--out DIR`. See the [command-line reference](https://www.ddd3h.com/ignisyeet/docs/usage.html) and the [configuration reference](https://www.ddd3h.com/ignisyeet/docs/config.html).

## Documentation

| Chapter | Content |
|---|---|
| [Getting started](https://www.ddd3h.com/ignisyeet/docs/quickstart.html) | Install and fly the sample rocket |
| [Usage](https://www.ddd3h.com/ignisyeet/docs/usage.html) | Commands, output files, exit status, plots and KML |
| [Configuration](https://www.ddd3h.com/ignisyeet/docs/config.html) | Every configuration key, with type, default and range |
| [Workflows](https://www.ddd3h.com/ignisyeet/docs/workflows.html) | Own rocket, motor, wind, dispersion, keep-out distance |
| [CFD](https://www.ddd3h.com/ignisyeet/docs/cfd_usage.html) | Building aerodynamic tables with CFD |
| [Models](https://www.ddd3h.com/ignisyeet/docs/intro.html) | Coordinates, geometry, aerodynamics, environment, dynamics, descent, dispersion |
| [Verification and validation](https://www.ddd3h.com/ignisyeet/docs/verification.html) | Evidence for each model and its limits |
| [Error and warning codes](https://www.ddd3h.com/ignisyeet/docs/errors/index.html) | Every error and warning, with its cause and fix |
| [Developer guide](https://www.ddd3h.com/ignisyeet/docs/development.html) | Crate architecture, build, tests, release |

To build the HTML or PDF version from `doc/` (Sphinx), see the [developer guide](https://www.ddd3h.com/ignisyeet/docs/development.html):

```sh
cd doc && make html     # doc/build/html/index.html
cd doc && make pdf      # doc/build/latex/ignisyeet.pdf
```

To build the whole site (the project page and the R&D reports with the documentation under `docs/`):

```sh
scripts/build_site.sh   # site/index.html
```

## Development

`cargo test --release`, `cargo clippy --all-targets -- -D warnings` and `cargo fmt --all -- --check` must pass. A release is made by pushing a tag equal to the workspace version; see the [developer guide](https://www.ddd3h.com/ignisyeet/docs/development.html).

## License

IgnisYeet is free software under the **GNU General Public License, version 3 or later** (`GPL-3.0-or-later`; full text in [`LICENSE`](LICENSE), no warranty). Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke).

As an additional term under section 7(b) of the GPLv3, the attribution "IgnisYeet by 西濱大将 (NISHIHAMA Daisuke)" and the copyright notice must be preserved in the source files, the documentation and the program's startup banner and `--version` output, and modified versions must be marked as changed. The exact wording is in [`NOTICE`](NOTICE).

## Citation and contact

These are polite requests, **not conditions of the license**. If you use IgnisYeet in publications, reports or presentations, please cite it ([`CITATION.cff`](CITATION.cff); GitHub shows a "Cite this repository" button). If you use it in a project or a derived work, please let the author know. For bug reports and feature requests, open an [issue](https://github.com/ddd3h/ignisyeet/issues) or write to `daisukenishihama63@gmail.com`.
