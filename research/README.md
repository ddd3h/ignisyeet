# IgnisYeet research

| Study | Status | Report | Paper |
|---|---|---|---|
| NASA WIND V&V of the aerodynamic methods | written; what it did not obtain is listed below | `IY-TR-2026-01/nasa_vv/report/ja/report.md` (Japanese, not published) | `IY-TR-2026-01/paper/en/`, `IY-TR-2026-01/paper/ja/`; web page `/research/IY-TR-2026-01/` (English) and `/research/IY-TR-2026-01/ja/` (Japanese) |
| Validation against launch records of CORE | written | none (the launch data of CORE are not published) | `IY-TR-2026-02/paper/en/`, `IY-TR-2026-02/paper/ja/`; web page `/research/IY-TR-2026-02/` (English) and `/research/IY-TR-2026-02/ja/` (Japanese) |

## IY-TR-2026-01 (NASA V&V)

The study is the technical report IY-TR-2026-01. The code is the Python package `nasa_vv`
in `IY-TR-2026-01/nasa_vv/`; the sources of the two papers are in `IY-TR-2026-01/paper/`.

Applies the NASA Glenn WIND/NPARC verification and validation tutorial
(https://www.grc.nasa.gov/www/wind/valid/tutorial/tutorial.html, following
AIAA G-077-1998) to the IgnisYeet aerodynamic methods, in three layers:

- Layer 0: SU2 run directly with IgnisYeet's numerics on problems that have an exact
  solution (wedge shock, Taylor-Maccoll cone, Prandtl-Meyer expansion, laminar flat plate),
  and the turbulent flat plate of the product's documentation.
- Layer 1: the 10 degree cone-cylinder through the whole `ignisyeet aero` pipeline.
- Layer 2: the sample rocket and the Basic Finner, with the tutorial's six steps (program
  check, iterative convergence, consistency, spatial convergence, temporal convergence,
  model uncertainty and validation against the DREV-TM-9703 measurements).

### Status

The Japanese report and the English and Japanese papers are written. The report's numbers come
from the files in `IY-TR-2026-01/nasa_vv/results/`, from the product's data under `../doc/data/`, or from
the product's documentation; the report names the source next to each table. The report
states what the study did not obtain (its section 5), and so does the paper:

- The grid convergence index (GCI) of the Basic Finner RANS case (Mach 1.832) was not
  obtained: the alpha = 2 degree solution does not converge on any of the three levels.
- The GCI of layer 1 was not obtained: the finest grid does not converge, so every row is
  refused, so the layer 1 wall pressure coefficient has no band. It is plotted against
  Taylor-Maccoll for each level (`IY-TR-2026-01/nasa_vv/figures/layer1_cp.svg`), with the fine level marked
  as not accepted.
- The Basic Finner comparison with the measurements
  (`IY-TR-2026-01/nasa_vv/figures/validation_bands.svg`) has a CFD band only as a grid-sensitivity box for
  the Euler CNalpha at Mach 2.375, not an established GCI; there is no band for RANS or for CX0.
- The product's grids are not geometrically similar, so a GCI on them depends on the
  definition of the grid size and is reported for two definitions.
- Temporal convergence does not apply to the steady CFD; the 6-DOF integrator is studied
  instead.

### Results files

All files are in `IY-TR-2026-01/nasa_vv/results/`. The comment lines (`#`) at the top of each file state
its sources and conventions. A producer is run with
`cd research/IY-TR-2026-01 && uv run --project nasa_vv python -m nasa_vv.cases.<module>`; the producers
that read CFD output take `--work <directory>`.

| File | Holds | Producer |
|---|---|---|
| `layer0.csv` | Wedge, cone and expansion on three nested grids: values, difference from the exact solution, residual drop, wall entropy and other diagnostics | `layer0` |
| `layer0_gci.csv` | Layer 0 observed order, extrapolated value, GCI, true error and whether the GCI bounded it (laminar plate rows included) | `layer0`, `layer0_plate` |
| `layer0_plate.csv` | Laminar flat plate at Mach 0.2 against Blasius: Cf, displacement and momentum thickness, leading edge, domain sensitivity, residual drop | `layer0_plate` |
| `cone10_reference_check.csv` | NPARC cone10 table against Taylor-Maccoll, value by value | no producer module; the Taylor-Maccoll column is `nasa_vv.exact.taylor_maccoll` |
| `cone_shock_angle_sources.csv` | Independent sources for the shock angle of the 10 degree cone at Mach 2.35 | no producer module; compared in `tests/test_exact.py` |
| `massflux.csv` | Far-field mass-flux balance of the layer 0 cases | `massflux` |
| `layer1_cone.csv` | Cone-cylinder through the product pipeline: wall Cp per grid, difference from exact, solver verdict, state of the surface output files | `layer1_cone` |
| `layer1_gci.csv` | Layer 1 GCI rows (all refused) with the reason | `layer1_cone` |
| `layer0_vs_layer1.csv` | Layer 0 against layer 1 errors for the cone (the pipeline's contribution is not evaluated) | `layer1_cone` |
| `gci_existing.csv` | GCI of the studies already in `../doc/data`: turbulent flat plate (with its differences from the TMR value and the empirical correlations), sample rocket RANS, Basic Finner Euler | `existing_data` |
| `sample_euler_levels.csv` | Sample rocket Euler, three grid levels and the non-mirrored medium level: solutions, residual drops, verdicts | `sample_euler` |
| `gci_sample_euler.csv` | GCI of the sample rocket Euler grid family at Mach 0.3, 0.8 and 2 | `sample_euler` |
| `basic_finner_rans_levels.csv` | Basic Finner RANS at Mach 1.832, three grid levels: solutions, residual drops, the product's verdicts | `basic_finner_rans` |
| `gci_basic_finner_rans.csv` | Basic Finner RANS GCI rows (all refused) with the reason | `basic_finner_rans` |
| `iterative.csv` | Iterative error against the GCI, per quantity | `iterative` |
| `consistency.csv` | CN(0) = 0, antisymmetry in alpha and the d'Alembert checks | `consistency` |
| `temporal.csv` | Step-size convergence of the 6-DOF integrator and the control experiments | `temporal` |
| `model_uncertainty.csv` | Euler against RANS-SA for the same body and condition, set against both GCIs | `model_uncertainty` |
| `turbulence_models.csv` | Turbulent flat plate under Spalart-Allmaras and Menter SST on SU2, and the comparison with the TMR CFL3D and FUN3D values | `turbulence_models` |

`massflux` writes its check line (the extra analysed markers did not change the solve) only
when it is given the layer 0 runs to compare with:
`python -m nasa_vv.cases.massflux --reference ~/.cache/nasa_vv_layer0`.

The product's tables that the report rests on (the Basic Finner tables `summary_vs_measured.csv`, `cfd_rans.csv`,
`cfd_euler.csv`, `mesh_check.csv` of `../doc/data/validation/basic_finner/`; `rans_vs_euler.csv`, `rans_flatplate.csv`,
`asymmetry_study.csv` and `sample_euler_cases.csv` of `../doc/data/cfd/`; and `provenance.json` with the three histories
`history_m0.800_a00.00.csv`, `history_m2.000_a00.00.csv` and `history_m2.000_a04.00.csv` of `../doc/data/cfd/fields/`)
are read from their copies in `IY-TR-2026-01/nasa_vv/inputs/`: the inputs of the report as they were at its release
(commit 5408664), not the current data of the product, which moved on after it. The results keep the `doc/data` paths as
labels.

### Build and run

Tests:

    cd research/IY-TR-2026-01 && uv run --project nasa_vv --group dev python -m pytest nasa_vv/tests/ -q

The Japanese report `IY-TR-2026-01/nasa_vv/report/ja/report.md` is the study's long-form record
and is not published. The papers are published on the R&D page of the website, in English
at `/research/IY-TR-2026-01/` and in Japanese at `/research/IY-TR-2026-01/ja/`; those pages, their
PDFs and figures are written by `../web/scripts/make_tr_page.py` (see its docstring), and the link-preview image
(`web/public/research/IY-TR-2026-01/ogp.png`, with the Japanese and the English title) by
`../web/scripts/make_tr_ogp.py`.

The papers (`IY-TR-2026-01/paper/en/main.pdf` in English, `IY-TR-2026-01/paper/ja/main.pdf` in Japanese; two-column
format of `IY-TR-2026-01/paper/labreport.cls`; need `latexmk` with LuaLaTeX and `rsvg-convert` or `inkscape`,
which convert the SVG figures to PDF):

    cd research/IY-TR-2026-01/paper/en && make
    cd research/IY-TR-2026-01/paper/ja && make

The two figures (`IY-TR-2026-01/nasa_vv/figures/`; `make_tr_page.py` crops them for the web pages):

    cd research/IY-TR-2026-01 && uv run --project nasa_vv python -m nasa_vv.plots

SU2 output, meshes and the CFD work directories are not committed. The layer 0 producers
run SU2 under `~/.cache`; the layer 1 and layer 2 producers collect CFD that was run
separately (on the lab cluster for the three-dimensional cases).

## IY-TR-2026-02 (validation against launch records of CORE)

The technical report IY-TR-2026-02 compares the apogees and landing points computed by IgnisYeet 0.5.0 with six past
launches of the student rocket club CORE (Challengers of Rocket Engineering), with the four aerodynamic methods.
The launch records, the thrust records and the drawings of the rockets belong to CORE and are not published; so are the
configurations and scripts that read them. This directory holds the paper only:

- `IY-TR-2026-02/paper/ja/paper.typ`: the Japanese paper; `IY-TR-2026-02/paper/en/paper.typ`: the same paper in English.
- Beside each: `tab_results.typ` (the cells of the results table of appendix B), `refs.bib`, `apj-linked.csl` (the
  bibliography style), `iyreport.typ` and `ignisyeet-logo.pdf` (the layout of the IgnisYeet technical reports, the same
  as that of IY-TR-2026-01) and `fig/*.pdf` (the figures). The figures and the table cells were made from the launch
  records and are kept as they are.

The papers need typst 0.15 and the fonts STIX Two Text, STIX Two Math, IPAexMincho and Noto Sans CJK JP:

    cd research/IY-TR-2026-02/paper/ja && typst compile paper.typ
    cd research/IY-TR-2026-02/paper/en && typst compile paper.typ

The web pages, their PDFs and the SVG figures are written by `../web/scripts/make_typst_tr_page.py` (see its docstring):

    python3 web/scripts/make_typst_tr_page.py --lang en
    python3 web/scripts/make_typst_tr_page.py --lang ja

The link-preview image of both pages (`web/public/research/IY-TR-2026-02/ogp.png`, with the Japanese and the English
title) is drawn by `../web/scripts/make_tr_ogp.py`:

    uv run --project doc python web/scripts/make_tr_ogp.py --report IY-TR-2026-02
