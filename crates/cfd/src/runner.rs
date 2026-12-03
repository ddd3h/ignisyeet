// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Case runner: queue, SU2 processes, live progress, resume, failure handling.
//!
//! # Scheduling
//!
//! Cases are ordered by Mach, then alpha ([`crate::case::case_list`]). A case is *ready* when the
//! case it warm-starts from ([`crate::case::warm_start_source`]) has finished (successfully or
//! not; after a failure the dependant starts from the freestream). Up to `parallel_cases` ready
//! cases run concurrently, lowest index first. So the alpha sweeps of all Mach numbers run in
//! parallel after the lowest-alpha column has been solved Mach by Mach.
//!
//! # One case
//!
//! Directory `<workdir>/mXXX_aYY/` with `case.cfg`, `su2.log`, `history.csv`, `surface_flow.csv`
//! (RANS cold starts also `case_startup.cfg`, `su2_startup.log`, `history_startup.csv` of the first-order stage)
//! and, when finished, `done.json` (input hash, coefficients, convergence). A valid `done.json`
//! makes the case a no-op on the next run (resume). A failed case leaves `failed.json` instead (the error and the
//! classification of the history it left, see [`crate::case::FailedRecord`]); it is never read by the resume check, so the
//! case runs again. The SU2 command is
//! `mpirun -n <ranks> --bind-to none SU2_CFD case.cfg`, or plain `SU2_CFD case.cfg` for one rank.
//! `history.csv` is polled once a second for the live progress.
//!
//! # Acceptance (Euler)
//!
//! SU2 runs to a residual floor far below the target (`CONV_RESIDUAL_MINVAL = min(log10 convergence - 2, -14)`, see
//! `su2cfg`); the runner decides. "Settled" is [`History::euler_trend_settled`]: over the last `stable_window` rows the
//! range of `CFx`, `CFz` (`CFy` with sideslip) is within 0.2 % of the force scale and the centre of pressure within
//! 0.002 body lengths, and so is their change still to come, extrapolated from the trend over the window: over the time
//! constant of the density residual while it still falls, over two windows once it does not
//! ([`History::residual_horizon`]). The iteration limit takes no part in any rule.
//!
//! * Early stop, checked once a second from `min_iterations` on, like every decision ([`euler_stop`]): the residual target
//!   reached (and at least `stable_window` rows), or practically converged (the density residual 3 orders below its peak and
//!   the coefficients flat over `stable_window`, see `History::coefficients_stable`), each with the coefficients settled, **and** the
//!   classification of the history so far ([`crate::convergence::classify`]) is `converged`. The classifier takes the
//!   level of an equation as the largest residual of the last 20 rows, so a residual that has just crossed the target does
//!   not satisfy it yet; the case runs on until it does, or to the iteration limit. SU2 is then asked to finish (see
//!   "Stopping SU2" below): it writes its restart and surface files and exits, and the case is judged on the history and the
//!   verdict of that decision (the rows SU2 writes until it exits cannot overturn it). The decision row is the first row at which
//!   the rule holds, every row tried in turn ([`first_row`]). Target reached: `converged`,
//!   coefficients of the decision row; practically converged: accepted, `converged = false`, coefficients averaged over the
//!   last `n / 4` rows (2 to 100).
//! * The residuals stopped falling ([`euler_decision`]): from `min_iterations` on, the classification of the history so far is
//!   `stalled` or `limit_cycle` and the coefficients are stationary over two windows: SU2 is asked to finish and the case is
//!   kept as not converged with that classification, coefficients averaged over the two windows (IY-F520). The slope limiter
//!   stays active in every iteration (`su2cfg`); coefficients that the switching of the limiter keeps oscillating are not
//!   stationary, and such a case runs to the iteration limit. The iteration limit is a backstop: no decision depends on it.
//! * No early stop (the iteration limit, a timeout, SU2's own stop at its residual floor): the history is classified and
//!   [`limit_outcome`] decides. A case whose status is `converged`, `unfinished`, `stalled` or `limit_cycle` is *kept*,
//!   with that status in `done.json`: `converged = true`, coefficients of the last row, when the target was reached, the
//!   coefficients settled and the status is `converged` (what the early stop asks); otherwise accepted, `converged =
//!   false`, coefficients averaged over the last `n / 4` rows (2 to 100), with a warning ([IY-F529], and [IY-F524] when the
//!   coefficients have not settled). The quality map of the table and the exit status of `sim` and `dispersion` take the
//!   status from there.
//! * Otherwise (SU2 error, no history, no finite coefficients, a `diverged` or `unknown` classification) the case is
//!   *failed*: no `done.json`, the table builder bridges it by interpolation.
//!
//! # RANS
//!
//! Every Mach number has its own mesh (the prism layer follows its freestream, see [`crate::mesh`]); the cases of a Mach
//! number read that mesh ([`RunSetup::mesh_for`]) and the input hash of a case holds the hash of that mesh. A restart
//! file therefore never meets a mesh other than the one it was written on: the warm-start chains below stay within one
//! Mach number.
//!
//! A cold case runs the first-order startup and then the second-order stage in its directory (see `su2cfg`); a
//! warm start (alpha and beta chains of one Mach number; every Mach number starts cold, see
//! [`crate::case::warm_start_source_for`]) runs the second-order stage only, from the neighbour's restart file,
//! which must carry the SA variable (an Euler solution never seeds a RANS case). A warm start that the divergence rule
//! kills is solved again once from the same restart with the SA equation at [`crate::su2cfg::RANS_WARM_RETRY_TURB_CFL`]
//! of the flow CFL (IY-F551); one that fails after that, or in another way, is solved again cold. A diverging startup or
//! second-order stage of a cold case is repeated once with conservative settings (see `su2cfg`). The reference of the
//! acceptance is the residual peak of the cold startup stage
//! ([`ResidualPeak`], stored in `done.json` and passed along the warm chain), raised to the run's own peak when
//! that is higher; a residual drop measured from a warm run's own (low) peak would accept it too early. The drops
//! are taken from the largest residual of the last [`RANS_RESIDUAL_ROWS`] rows. [`rans_verdict`] gives one of:
//!
//! * [`RansVerdict::Converged`]: density residual 3 and SA residual 2 orders below the reference, the coefficients
//!   flat over `stable_window` iterations ([`History::rans_coefficients_stable`]: forces 0.5 % of the force scale,
//!   centre of pressure 0.002 body lengths), and their change still to come, extrapolated from the trend over the
//!   window over the time constant of the slowest of the density and SA residuals that still fall, or over two windows
//!   once neither falls ([`History::rans_trend_settled`]), within the same tolerances. On the TMR
//!   flat plate (69 x 49 to 273 x 193, M 0.2 and M 2) the drag at the stop is then within 0.6 % of the last iteration
//!   of each run (flatness alone: up to 1.9 %), at the cost of up to 500 more iterations on the finest grid. The runs
//!   went 8 orders down, the M 2 137 x 97 run only 5.8 orders in its 20000 iterations.
//! * [`RansVerdict::Stalled`]: the median density residual of the last `stable_window` rows at least
//!   [`RANS_STALL_RHO_DROP`] orders below the reference and no more than [`RANS_STALL_PROGRESS`] below the median of
//!   the window before, with the coefficients flat and settled over both windows: accepted, `converged = false`,
//!   coefficients averaged over both windows, the residual level and the force spread in a warning; `done.json`
//!   (`stalled`, `residual_drop`), `cfd_cases.csv` (`rans_verdict = stalled`) and `cfd_report.json`
//!   (`stalled_cases`) record it.
//! * [`RansVerdict::LimitCycle`]: density residual 2 orders below the reference and the forces oscillating within
//!   1 % of the force scale ([`History::limit_cycle`]): accepted with the window average, `converged = false`.
//! * [`RansVerdict::Rejected`]: a warm start is solved again cold first; then [`limit_outcome`] decides as for Euler: kept
//!   (accepted, `converged = false`, the average over the last `stable_window` rows as for a limit cycle,
//!   `rans_verdict = not_converged`) or failed. A `Converged` verdict at the end of the run (no stop decision) is kept the same
//!   way when the classification is not `converged`.
//!
//! A case started from the freestream that ends on a `Stalled` verdict with the density residual short of [`RANS_RHO_DROP`] below
//! the peak of its own startup ([`cold_stall`]: that peak lies only 2-3 orders above the floor of the second-order stage) is solved
//! again at the end of the run as a warm start from the converged case of its Mach number nearest in angle of attack
//! ([`recheck_stall`]); with `recheck_stalls = "any"`, so is every other stalled case at sideslip 0 without roll. Converged by the
//! rules and with coefficients that agree with the stalled result (with `recheck_match = "table"`, the default, those the table
//! reads: the axial force alone at alpha 0 of a mirror table of a shape symmetric about both planes whose angles all have a result
//! at both signs, [`normal_read`]), the re-solve becomes the case's result (IY-F535); otherwise the stalled result is kept
//! (IY-F536). A re-solve that the divergence rule kills is run once more from the same restart with the SA equation at
//! [`crate::su2cfg::RANS_WARM_RETRY_TURB_CFL`] of the flow CFL (IY-F551) before it counts as failed. A stall of an earlier run is
//! checked the same way, its neighbour solved again when the restart file it needs is gone, and the verdict of a re-check of an
//! earlier run is judged again with the options of the run from the two kept results, without a solve ([`rejudge_recheck`]).
//!
//! Every end but a `Converged` one the classification confirms goes through [`limit_outcome`] ([`rans_end`]): a case classified
//! `diverged` or `unknown` fails (IY-F119) whichever verdict ended it, a `Stalled` or `LimitCycle` one included, and a warm
//! start is solved again cold first (not when it ended at the time limit).
//!
//! The runner checks the verdict once a second after `min_iterations` and stops SU2 at `Converged` once the classification of
//! the history so far is `converged` as well, and at `Stalled` unless that classification is `diverged` or `unknown` ([`rans_stop`]:
//! the stall stop waits like the converged stop, and the case runs on to the iteration limit, the time limit or SU2's own stop, where
//! [`rans_end`] decides; a stalled case ends as not converged); SU2 is asked to finish, and the case is judged on the history and
//! verdict of that decision: the first row at which the rule holds, every row tried in turn ([`first_row`]), so that the judged row
//! does not depend on when the looks fell. Without a stop the verdict is taken at the end. Stalled and limit-cycle cases are listed
//! as unconverged (`status = unconverged` in `cfd_cases.csv`). After acceptance the wall y+ of `surface_flow.vtk` is checked: a 95th percentile above 3
//! (resolved wall) is recorded as a warning in `done.json`.
//!
//! # Classification
//!
//! Every case is classified by [`crate::convergence::classify`] from all residual columns and the coefficient history cut
//! at the judged row (the stop decision, else the last row), and the classification is stored in `done.json`
//! (`convergence`). A failed case is classified from the history it left. The classification decides which early stops
//! accept a case ([`euler_stop`], [`rans_stop`]) and what becomes of a case that ends without one ([`limit_outcome`]); the
//! solver is not steered by it. The stop rules and the stored classification use the same circumstances, so a case that
//! is accepted as `converged` is classified `converged`. A RANS case is measured against the cold-start peaks of its
//! chain: its own first-order stage, or those of the neighbour it restarts from.
//!
//! The command of a run (the MPI launcher) is started in a process group of its own. On Ctrl-C / SIGTERM, when the time limit
//! comes and the SU2 processes cannot be asked to finish, and when SU2 does not exit within [`FINISH_GRACE`] of the request, the
//! runner sends SIGTERM to that group and, a moment later, SIGKILL to it and to every process below the launcher: Open MPI 5
//! starts the ranks in process groups of their own, which the group does not hold. Finished cases keep their `done.json`.
//!
//! # Commands, divergence and stopping
//!
//! The command line is `mpirun -n <ranks> --oversubscribe --bind-to none SU2_CFD case.cfg`; a run is a single node, so
//! MPI communicates through shared memory only. The second-order stage of a RANS case is read once a second; a
//! divergence stops SU2 at once ([`History::rans_divergence`]: on the median of the last five rows the density
//! residual 2 orders (the SA residual 3 orders) above its minimum since row 10, a non-finite value, or a force
//! coefficient above 100). A diverged first-order stage is repeated once with the adaptive CFL capped at `4 cfl`
//! (normally `40 cfl`) and the SA equation at 0.2 of the flow CFL; the second-order stage keeps those settings. A
//! diverged second-order stage of a cold case is repeated once from the startup solution with the same settings. A diverged
//! second-order stage of a warm start is repeated once from the same restart with the SA equation at 0.2 of the flow CFL, the CFL
//! limit of the flow equations unchanged (IY-F551); when that diverges as well, the case is solved from the freestream (IY-F525),
//! and the re-solve of a stall is given up (IY-F536).
//! Every repeat is recorded as a warning; a second divergence fails the case. Failed cases are reported together at the
//! end as `error[IY-F1nn]: aero.cfd: case ... failed: <reason>`;
//! a kill by signal 9 adds the memory estimate per case to the reason. Case directories are named
//! `m0.800_a04.00` (negative angles `a-04.00`, sideslip `_b04.00`, roll cases `_r+0.0100` and `_r-0.0100`).
//!
//! # Stopping SU2
//!
//! An early stop and the timeout ask SU2 to finish ([`StopAction::Finish`]): SIGTERM goes to the SU2 processes alone (never to
//! the MPI launcher or the process group) and the runner waits for SU2 to exit by itself. SU2 8.3.0 turns SIGTERM into a
//! convergence flag; the iteration that follows ends the run, and SU2 writes every output file anew (restart, surface CSV and VTK:
//! each file is deleted and created again) before it exits. The files are then those of the last history row, and a run that is
//! killed in the middle of that write leaves a cut file in place of a good one, which is what `mpirun` does to the ranks when it
//! gets the signal ("Abort is in progress"). The source (`SU2_CFD/src/...` of SU2 8.3.0): the order of an iteration is
//! `Iterate`, `Monitor` (the history row, flushed: `CFluidIteration.cpp:412`, `COutput.cpp:211`, `:1127`), `Output` (the
//! periodic files for `Iter > 0` and `Iter % OUTPUT_WRT_FREQ == 0`, `COutput.cpp:2056`) and the next iteration, so a history row
//! N + 1 exists only after the files of iteration N are closed. If the SU2 processes cannot be found by name below the launcher
//! the case is not stopped: SU2 runs to its end and the case is judged where the decision was taken (warning `IY-F530`, said
//! at once, kept in `done.json` and counted in `cfd_report.json`). Whatever ended SU2, the files it left are checked before
//! anything reads them ([`crate::outputs`]): a restart whose size is not the one its header gives, a VTK whose counts do not hold,
//! or a CSV with too few rows is an error of the case (`IY-F124`, `IY-F125`); after a stop (SU2 asked to finish, or ended by the
//! runner) all three files have to be there, since SU2's final write creates them. A non-zero exit status after the request, or
//! a kill after the wait ran out, is a warning (`IY-F531`). The size check cannot see a part of a restart file that was never
//! written (MPI-IO writes every rank's part at its own offset); that is why SU2 is let to finish and not killed. A result found
//! on disk with a cut restart file is solved again. The runner terminates a diverged solution with SIGTERM to the launcher's
//! process group instead (its files are not used): the launcher aborts the job and takes its ranks with it, and what is left
//! of the run after 30 s is killed (see above).
//!
//! # Verification record
//!
//! The acceptance rules were set with the measurements in `doc/data/cfd` (`rans_flatplate.csv` for the flat-plate
//! replay of the stopping rule, `rans_table_cases.csv` for the 20-case RANS table, `fin_resolution.csv` and
//! `mesh_convergence.csv` for the Euler mesh studies). Euler: 0.56 % low `CN` at the iteration where the density
//! residual first reached 1e-6 (M 0.8 sample rocket), which is why the residual alone does not stop a case.

use crate::case::{
    case_hash, case_list, read_done, warm_start_source_for, write_done, write_failed, AxialRecord, CaseResult, CaseSpec, FailedRecord, ResidualPeak,
};
use crate::config::{AlphaMode, CfdOptions, FlowModel, RecheckMatch, RecheckStalls};
use crate::convergence::{classify, Classification, Criteria, Reference, Run, Status, ZeroAngleScale};
use crate::forces::{BodyCoeffs, BodyCoeffs6, MarkerCoeffs, Su2Coeffs, Su2Coeffs6};
use crate::history::{summarize, History, HistorySummary, StabilityKind};
use crate::su2cfg::{su2_config_case, CaseFiles, RefDims, Stage, STARTUP_RESTART};
use crate::table::SolvedPoint;
use crate::tools::{self, ToolReport};
use crate::CfdStage;
use aero::atmosphere::Atmosphere;
use anyhow::{anyhow, bail, Context, Result};
use std::path::{Path, PathBuf};
use std::process::{Child, Stdio};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc;
use std::time::{Duration, Instant};

/// A mesh of the run and the Mach number it belongs to.
#[derive(Debug, Clone, PartialEq)]
pub struct MeshRef {
    /// The Mach number of a RANS mesh (one mesh per Mach number); `None` for the mesh that serves every case (Euler).
    pub mach: Option<f64>,
    pub hash: String,
    pub file: PathBuf,
    /// The unrounded hash the mesh was stamped with before its numbers entered the hash rounded
    /// ([`crate::mesh::stored_mesh`]): a result recorded under it is a result of this mesh.
    pub previous: Option<String>,
}

/// Everything the runner needs.
pub struct RunSetup<'a> {
    pub opt: &'a CfdOptions,
    pub dims: RefDims,
    pub atm: Atmosphere,
    /// The meshes of the run: one per Mach number for RANS, a single one without a Mach number for Euler. The cases of a
    /// Mach number read its mesh ([`RunSetup::mesh_for`]) and nothing else.
    pub meshes: Vec<MeshRef>,
    pub work: PathBuf,
    /// MPI ranks per case and concurrent cases (resolved by [`crate::plan_resources`]).
    pub ranks: usize,
    pub parallel: usize,
    pub tools: &'a ToolReport,
    /// Euler: the power-on axial coefficient the table adds to the CFD axial force at a node, of the Mach number and the total angle
    /// of attack in radians ([`crate::forces::axial_addition`] with the options of the table). The cases are judged on the scales
    /// their coefficients enter the table with ([`judge_on_table_scales`]). `None`: the axial force keeps the force scale.
    pub table_axial: Option<&'a (dyn Fn(f64, f64) -> f64 + Sync)>,
}

impl RunSetup<'_> {
    /// The mesh the cases of the Mach number `mach` run on: the mesh made for that Mach number, else the one mesh of the
    /// run. A case never reads the mesh of another Mach number.
    pub fn mesh_for(&self, mach: f64) -> &MeshRef {
        self.meshes
            .iter()
            .find(|m| m.mach == Some(mach))
            .or_else(|| self.meshes.iter().find(|m| m.mach.is_none()))
            .unwrap_or_else(|| panic!("the run has no mesh for M = {mach}"))
    }
}

/// Result of one case of the matrix.
#[derive(Debug, Clone)]
pub struct CaseOutcome {
    pub spec: CaseSpec,
    /// `None`: the case failed (see `error`).
    pub result: Option<CaseResult>,
    pub error: Option<String>,
    /// Taken from an earlier run (`done.json`).
    pub cached: bool,
    /// Started from a neighbour's restart file.
    pub warm: bool,
    /// Classification of the history a failed case left behind (`result` is `None`; `unknown` without a history).
    /// A finished case carries its classification in `result`.
    pub assessment: Classification,
}

impl CaseOutcome {
    /// The convergence classification of the case: that of the result, else that of the failed run.
    pub fn convergence(&self) -> &Classification {
        self.result.as_ref().map_or(&self.assessment, |r| &r.convergence)
    }
}

static CANCEL: AtomicBool = AtomicBool::new(false);

/// Unix process-group and signal handling. The CFD mode needs a Unix-like system; elsewhere `run_all` fails early.
#[cfg(unix)]
mod sys {
    use super::CANCEL;
    use std::os::unix::process::CommandExt;
    use std::process::{Child, Command};
    use std::sync::atomic::Ordering;

    pub const SIGTERM: i32 = libc::SIGTERM;
    pub const SIGKILL: i32 = libc::SIGKILL;

    extern "C" fn on_signal(_: libc::c_int) {
        CANCEL.store(true, Ordering::SeqCst);
    }

    /// Installs the Ctrl-C / SIGTERM handlers for the duration of a run.
    pub struct SignalGuard;

    impl SignalGuard {
        pub fn new() -> Self {
            CANCEL.store(false, Ordering::SeqCst);
            unsafe {
                libc::signal(libc::SIGINT, on_signal as *const () as usize);
                libc::signal(libc::SIGTERM, on_signal as *const () as usize);
            }
            SignalGuard
        }
    }

    impl Drop for SignalGuard {
        fn drop(&mut self) {
            unsafe {
                libc::signal(libc::SIGINT, libc::SIG_DFL);
                libc::signal(libc::SIGTERM, libc::SIG_DFL);
            }
        }
    }

    pub fn own_group(c: &mut Command) -> &mut Command {
        c.process_group(0)
    }

    pub fn kill_group(child: &Child, sig: i32) {
        unsafe {
            libc::kill(-(child.id() as i32), sig);
        }
    }

    /// Sends `sig` to the process `pid` alone, not to its group.
    pub fn signal(pid: i32, sig: i32) {
        unsafe {
            libc::kill(pid, sig);
        }
    }

    /// The running processes ([`Proc`]): from `/proc` (Linux), else from `ps` (macOS and other systems
    /// without it).
    pub fn process_table() -> Vec<super::Proc> {
        let from_proc: Vec<super::Proc> = std::fs::read_dir("/proc")
            .map(|rd| {
                rd.flatten()
                    .filter_map(|e| {
                        let pid: i32 = e.file_name().to_str()?.parse().ok()?;
                        super::parse_stat(pid, &std::fs::read_to_string(e.path().join("stat")).ok()?)
                    })
                    .collect()
            })
            .unwrap_or_default();
        if !from_proc.is_empty() {
            return from_proc;
        }
        Command::new("ps")
            .args(["-A", "-o", "pid=,ppid=,lstart=,comm="])
            .output()
            .map(|o| super::parse_ps(&String::from_utf8_lossy(&o.stdout)))
            .unwrap_or_default()
    }
}

#[cfg(not(unix))]
mod sys {
    use super::CANCEL;
    use std::process::{Child, Command};
    use std::sync::atomic::Ordering;

    pub const SIGTERM: i32 = 15;
    pub const SIGKILL: i32 = 9;

    pub struct SignalGuard;

    impl SignalGuard {
        pub fn new() -> Self {
            CANCEL.store(false, Ordering::SeqCst);
            SignalGuard
        }
    }

    pub fn own_group(c: &mut Command) -> &mut Command {
        c
    }

    pub fn kill_group(child: &Child, _sig: i32) {
        // Not reachable in practice: `run_all` refuses to start. Best effort only.
        let _ = child.id();
    }

    pub fn signal(_pid: i32, _sig: i32) {}

    pub fn process_table() -> Vec<super::Proc> {
        Vec::new()
    }
}

use sys::SignalGuard;

/// The command of one SU2 run (the MPI launcher, or SU2 itself for one rank), in a process group of its own, and the means to end
/// it; killed when dropped.
///
/// The launcher's group holds the launcher alone: Open MPI 5 (PRRTE) starts every rank in a process group of its own, so a signal
/// to the group reaches the ranks only as far as the launcher passes it on, and a launcher that is killed leaves them running
/// (SU2 catches SIGTERM). Every way of ending a run by force therefore looks up the processes below the launcher first and kills
/// them as well ([`Group::kill`]).
struct Group {
    child: Child,
    /// File name of the SU2 executable ([`su2_exe_name`]).
    exe: String,
    /// One rank: the child is SU2 itself.
    single: bool,
}

impl Group {
    /// Sends `sig` to the launcher's process group.
    fn signal_group(&self, sig: i32) {
        sys::kill_group(&self.child, sig);
    }

    /// The SU2 processes of the run: by name below the launcher ([`su2_processes`]). Empty when they cannot be told apart from it.
    fn su2_pids(&self) -> Vec<i32> {
        su2_processes(&sys::process_table(), self.child.id() as i32, &self.exe, self.single)
    }

    /// The processes below the launcher now, as the process table gives them with their start times (found before a signal goes
    /// out: a launcher that dies leaves its ranks to init, and they are no longer found below it).
    fn below(&self) -> Vec<Proc> {
        let table = sys::process_table();
        process_tree(&table, self.child.id() as i32).into_iter().filter_map(|p| table.iter().find(|t| t.0 == p).cloned()).collect()
    }

    /// SIGKILL to those of `procs` that are still there as the same process: the same number, name and start time (a number that
    /// the system has given to another process since is left alone, whatever that process is called).
    fn kill_left(procs: &[Proc]) {
        let now = sys::process_table();
        procs.iter().filter(|p| now.iter().any(|t| t.0 == p.0 && t.2 == p.2 && t.3 == p.3)).for_each(|p| sys::signal(p.0, sys::SIGKILL));
    }

    /// Ends the run by force (its files do not matter): SIGTERM to the launcher's group, `pause`, then SIGKILL to the group and to
    /// every process that was below the launcher when the first signal went out or is below it when the last one does, whatever
    /// its name (the ranks are in groups of their own; one that was started in between is found by the second note), and the wait
    /// for the launcher.
    fn kill(&mut self, pause: Duration) {
        let mut noted = self.below();
        self.signal_group(sys::SIGTERM);
        std::thread::sleep(pause);
        let later: Vec<Proc> = self.below().into_iter().filter(|p| !noted.iter().any(|q| q.0 == p.0 && q.3 == p.3)).collect();
        noted.extend(later);
        self.signal_group(sys::SIGKILL);
        Self::kill_left(&noted);
        let _ = self.child.wait();
    }
}

impl Drop for Group {
    fn drop(&mut self) {
        if matches!(self.child.try_wait(), Ok(None)) {
            self.kill(Duration::from_millis(200));
        }
    }
}

/// Text the input hash is taken of: the SU2 configuration with the work directory written as `<work>` (the mesh path is the
/// only place it appears; a table moved to another work directory keeps its hashes) and, for RANS, the base treatment (it
/// decides which force the stored axial coefficient holds but is not part of the SU2 configuration).
fn hash_text(setup: &RunSetup, spec: &CaseSpec) -> String {
    absolute_hash_text(setup, spec).replace(&format!("{}/", setup.work.display()), "<work>/")
}

/// [`hash_text`] with the absolute paths, the text the input hash was taken of before the work directory was left out of it. A
/// result recorded under its hash is reused in its own work directory and recorded again under the hash of [`hash_text`].
fn absolute_hash_text(setup: &RunSetup, spec: &CaseSpec) -> String {
    let cfg = base_config(setup, spec);
    if setup.opt.model == FlowModel::Rans {
        format!("{cfg}\n# base_from_cfd = {}", setup.opt.base_from_cfd())
    } else {
        cfg
    }
}

/// SU2 configuration text of a case without the restart line.
fn base_config(setup: &RunSetup, spec: &CaseSpec) -> String {
    su2_config_case(
        setup.opt,
        spec,
        &setup.dims,
        &setup.atm,
        &CaseFiles {
            mesh: setup.mesh_for(spec.mach).file.display().to_string(),
            restart_from: None,
            stage: Stage::Final,
            conservative: false,
            reduced_turb_cfl: false,
        },
    )
}

/// Number of grid levels SU2 reports in its "MG Level | CVs | Aggl. Rate" table (fine grid included; 0 when no table).
pub fn multigrid_levels_built(log_text: &str) -> usize {
    let Some(i) = log_text.find("Aggl. Rate") else { return 0 };
    log_text[i..].lines().skip(2).take_while(|l| l.starts_with('|')).filter(|l| l.split('|').nth(1).is_some_and(|c| c.trim().parse::<usize>().is_ok())).count()
}

/// SU2 builds the coarse grids by agglomeration and silently drops the levels when the mesh does not coarsen well
/// (wall-dominated tetrahedral meshes do not): say so once per run when `multigrid` was requested.
fn note_multigrid(opt: &CfdOptions, log: &Path) {
    static NOTED: AtomicBool = AtomicBool::new(false);
    let want = opt.multigrid_levels();
    if want == 0 || NOTED.load(Ordering::Relaxed) {
        return;
    }
    let built = multigrid_levels_built(&std::fs::read_to_string(log).unwrap_or_default()).saturating_sub(1);
    if built < want && !NOTED.swap(true, Ordering::Relaxed) {
        eprintln!(
            "note: aero.cfd: multigrid = {want} requested, but SU2 built {built} coarse grid level{} for this mesh (agglomeration of a wall-dominated tetrahedral mesh is poor); \
             {}",
            if built == 1 { "" } else { "s" },
            if built == 0 { "the cases run on the fine grid only, multigrid has no effect" } else { "the cases use the levels that exist" }
        );
    }
}

/// Excerpt of the SU2 log for an error message: the SU2 "Error" block when there is one (MPI noise
/// follows it), else the last `n` lines.
fn tail(path: &Path, n: usize) -> String {
    let t = std::fs::read_to_string(path).unwrap_or_default();
    let lines: Vec<&str> = t.lines().collect();
    if let Some(i) = lines.iter().position(|l| l.starts_with("Error") && !l.contains("UCX")) {
        return lines[i..(i + 6).min(lines.len())].join("\n");
    }
    let v: Vec<&str> = t.lines().rev().take(n).collect();
    v.into_iter().rev().collect::<Vec<_>>().join("\n")
}

enum Event {
    Progress { i: usize, iter: usize, residual: f64 },
    Finished { i: usize, outcome: Box<CaseOutcome> },
}

fn command(setup: &RunSetup, dir: &Path, cfg: &str, log: &str) -> Result<std::process::Command> {
    let t = setup.tools;
    let su2 = t.su2.path.clone().context("SU2_CFD not found")?;
    let mut c = if setup.ranks > 1 {
        let mpi = t.mpi.path.clone().context("mpirun not found")?;
        let mut c = tools::command(&mpi, t.prefix.as_deref());
        c.arg("-n").arg(setup.ranks.to_string()).args(["--oversubscribe", "--bind-to", "none"]).arg(&su2).arg(cfg);
        c
    } else {
        let mut c = tools::command(&su2, t.prefix.as_deref());
        c.arg(cfg);
        c
    };
    let log = std::fs::File::create(dir.join(log))?;
    // Single-node runs: shared-memory transport only (the TCP/UCX components probe network interfaces
    // and fail or spam errors on machines with virtual / unreachable interfaces).
    c.env("OMPI_MCA_btl", "self,sm").env("OMPI_MCA_osc", "^ucx").env("OMPI_MCA_pml", "ob1");
    c.current_dir(dir).env("OMP_NUM_THREADS", "1").stdin(Stdio::null()).stdout(log.try_clone()?).stderr(log);
    sys::own_group(&mut c);
    Ok(c)
}

/// What the early-stop check of [`solve`] asks for.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum StopAction {
    Continue,
    /// Stop now, the files do not matter (a diverged solution): SIGTERM to the launcher's process group (the ranks, which have
    /// process groups of their own, get it through the launcher, which aborts the job).
    Now,
    /// Ask SU2 to finish: it completes the iteration it is in, writes its restart and surface files, and exits by itself. The
    /// files are then those of the last history row, and complete (see [`solve`]).
    Finish,
}

/// How long SU2 is given to finish and exit after it was asked to (the final write of a large case takes some seconds); after
/// that it is killed and its files are checked like any other.
const FINISH_GRACE: Duration = Duration::from_secs(300);

/// [`FINISH_GRACE`]; the tests shorten it (milliseconds, 0: not set).
fn finish_grace() -> Duration {
    #[cfg(test)]
    {
        let ms = FINISH_GRACE_TEST_MS.load(Ordering::SeqCst);
        if ms > 0 {
            return Duration::from_millis(ms);
        }
    }
    FINISH_GRACE
}

#[cfg(test)]
static FINISH_GRACE_TEST_MS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// One SU2 process of a case.
struct Solve {
    /// `None`: the runner asked SU2 to finish (an early stop, the deadline) or ended it; then all the output files have to be
    /// there and whole ([`crate::outputs`]) and `exit` says how SU2 ended.
    status: Option<std::process::ExitStatus>,
    /// How SU2 ended whoever asked: `None` when the runner killed it (the wait after the request ran out, a diverged solution).
    exit: Option<std::process::ExitStatus>,
    timed_out: bool,
    /// An early stop was asked for but the SU2 processes could not be told apart from their MPI launcher, so SU2 was left to run
    /// to its own end (the decision of the runner stands: the case is judged where it was taken).
    ran_on: bool,
}

/// Name of the SU2 executable as the kernel keeps it for a process (the file name of the command).
fn su2_exe_name(setup: &RunSetup) -> String {
    setup.tools.su2.path.as_ref().and_then(|p| p.file_name()).map_or_else(|| "SU2_CFD".to_string(), |n| n.to_string_lossy().into_owned())
}

/// `comm`, the name the system keeps for a process (Linux: the first 15 characters of the file name; macOS: the path), is the
/// executable `exe`.
fn same_executable(comm: &str, exe: &str) -> bool {
    let comm = Path::new(comm).file_name().map_or(comm, |n| n.to_str().unwrap_or(comm));
    comm == exe || (comm.len() == 15 && exe.len() > 15 && exe.starts_with(comm))
}

/// A running process: `(pid, parent pid, name, start time)`. The start time is what tells a process from a later one that was given
/// the same number (Linux: field 22 of `/proc/<pid>/stat`, in clock ticks since the boot; `ps`: `lstart`); empty when the system
/// does not give it.
type Proc = (i32, i32, String, String);

/// A process from the line of `/proc/<pid>/stat`: `pid (name) state ppid ... starttime ...`; the name may hold spaces and
/// parentheses. The fields after the name are numbered from 3 (the state), so the start time, field 22, is the 20th.
#[cfg_attr(not(unix), allow(dead_code))]
fn parse_stat(pid: i32, stat: &str) -> Option<Proc> {
    let (open, close) = (stat.find('(')?, stat.rfind(')')?);
    let mut after = stat.get(close + 1..)?.split_whitespace();
    let ppid = after.nth(1)?.parse().ok()?;
    let start = after.nth(17).unwrap_or("").to_string();
    Some((pid, ppid, stat.get(open + 1..close)?.to_string(), start))
}

/// A process from each line of `ps -A -o pid=,ppid=,lstart=,comm=`: `lstart` is five words (`Sun Oct 18 02:35:11 2026`).
#[cfg_attr(not(unix), allow(dead_code))]
fn parse_ps(text: &str) -> Vec<Proc> {
    text.lines()
        .filter_map(|l| {
            let mut t = l.split_whitespace();
            let (pid, ppid) = (t.next()?.parse().ok()?, t.next()?.parse().ok()?);
            let start: Vec<&str> = t.by_ref().take(5).collect();
            let name = t.collect::<Vec<_>>().join(" ");
            (start.len() == 5 && !name.is_empty()).then(|| (pid, ppid, name, start.join(" ")))
        })
        .collect()
}

/// The processes below `root` in the process table (children, their children, ...), `root` not included.
fn process_tree(table: &[Proc], root: i32) -> Vec<i32> {
    let mut below = vec![root];
    let mut k = 0;
    while k < below.len() {
        let parent = below[k];
        below.extend(table.iter().filter(|t| t.1 == parent && !below.contains(&t.0)).map(|t| t.0).collect::<Vec<_>>());
        k += 1;
    }
    below.remove(0);
    below
}

/// The pids of the SU2 processes of the run started as `root` (the MPI launcher, or SU2 itself when `single`): the processes below
/// `root` that are the executable `exe`; for a single process `root` itself when none is found. Never the launcher: a signal to
/// `mpirun` makes it abort the job, which kills SU2 while it writes its files.
fn su2_processes(table: &[Proc], root: i32, exe: &str, single: bool) -> Vec<i32> {
    let mut below = process_tree(table, root);
    below.push(root);
    let found: Vec<i32> = table.iter().filter(|t| below.contains(&t.0) && same_executable(&t.2, exe)).map(|t| t.0).collect();
    if !found.is_empty() {
        found
    } else if single {
        vec![root]
    } else {
        Vec::new()
    }
}

/// Writes `cfg_text` to `dir/cfg`, runs SU2 on it (log `dir/log`) and polls `dir/history` once a second for the
/// progress and for `stop`. Returns `Err` only when cancelled.
///
/// **Stopping SU2 early.** SU2 8.3.0 catches SIGTERM (`COutput.cpp:56-59`, installed at `:173`): the handler only sets a flag, which
/// the convergence check of the next iteration turns into convergence on every rank (`COutput.cpp:971`, then a reduction over
/// the ranks). The solver then breaks out of its loop and the driver writes *all* output files (`CSinglezoneDriver.cpp:198`,
/// forced), each by deleting the old file and creating a new one (`CParallelFileWriter.cpp:201-223`), and exits by itself. So
/// the files of a stopped SU2 are complete when it is let alone for the few seconds that takes, and cut when it is killed in the
/// middle: `mpirun`, given SIGTERM, aborts the job and kills the ranks a moment later ("Abort is in progress"), and the file it
/// was rewriting, which replaced a good one, is the cut one. [`StopAction::Finish`] therefore sends SIGTERM to the SU2 processes
/// alone and waits for SU2 to exit by itself ([`FINISH_GRACE`]); the launcher is never signalled. The order of one iteration (the
/// history row, flushed, then the periodic files `CFluidIteration.cpp:404-422`: `Iterate`, `Monitor` with
/// `COutput::SetHistoryOutput`, `Output`) means a history row N + 1 exists only after the files of iteration N are closed. The
/// files of a stopped run are checked all the same ([`crate::outputs`]) before anything reads them.
#[allow(clippy::too_many_arguments)]
fn solve(
    setup: &RunSetup,
    i: usize,
    dir: &Path,
    (cfg, log, history): (&str, &str, &str),
    cfg_text: &str,
    deadline: Option<Instant>,
    stop: &dyn Fn(&History) -> StopAction,
    tx: &mpsc::Sender<Event>,
) -> Result<std::result::Result<Solve, String>> {
    std::fs::write(dir.join(cfg), cfg_text)?;
    // A history left by an earlier attempt must not be judged as this run's.
    let _ = std::fs::remove_file(dir.join(history));
    let mut cmd = command(setup, dir, cfg, log)?;
    let exe = su2_exe_name(setup);
    let mut child = match cmd.spawn() {
        Ok(c) => Group { child: c, exe, single: setup.ranks <= 1 },
        Err(e) => return Ok(Err(format!("[IY-F110] cannot start SU2: {e}"))),
    };
    // When SU2 was asked to finish, and whether the deadline did it.
    let mut finishing: Option<Instant> = None;
    let (mut timed_out, mut ran_on) = (false, false);
    // Asks SU2 to finish: SIGTERM to its own processes. `false`: they cannot be told apart from the launcher.
    let finish = |child: &Group| -> bool {
        let pids = child.su2_pids();
        pids.iter().for_each(|&p| sys::signal(p, sys::SIGTERM));
        !pids.is_empty()
    };
    let mut last_poll = Instant::now() - Duration::from_secs(10);
    loop {
        if CANCEL.load(Ordering::SeqCst) {
            child.kill(Duration::from_millis(300));
            bail!("[IY-F111] interrupted");
        }
        if let Some(st) = child.child.try_wait()? {
            return Ok(Ok(Solve { status: finishing.is_none().then_some(st), exit: Some(st), timed_out, ran_on }));
        }
        if deadline.is_some_and(|d| Instant::now() > d) && finishing.is_none() {
            timed_out = true;
            if finish(&child) {
                finishing = Some(Instant::now());
            } else {
                // The processes cannot be told apart from the launcher: the run is ended by force, all that is below it.
                child.kill(Duration::from_millis(500));
                return Ok(Ok(Solve { status: None, exit: None, timed_out, ran_on }));
            }
        }
        if finishing.is_some_and(|t| t.elapsed() > finish_grace()) {
            // SU2 did not exit in time: killed (with every process below the launcher), and its files checked like any other.
            child.kill(Duration::from_millis(500));
            return Ok(Ok(Solve { status: None, exit: None, timed_out, ran_on }));
        }
        if last_poll.elapsed() >= Duration::from_secs(1) {
            last_poll = Instant::now();
            if let Ok(h) = History::read(&dir.join(history)) {
                if let Some(r) = h.last_residual() {
                    let _ = tx.send(Event::Progress { i, iter: h.last_iteration(), residual: r });
                }
                if finishing.is_none() {
                    match stop(&h) {
                        StopAction::Continue => {}
                        StopAction::Now => {
                            // The launcher aborts the job on SIGTERM and takes its ranks with it; what is left of the run when the
                            // launcher has ended, or after 30 s, is killed (`child` is dropped on return, and kills a launcher
                            // that is still there).
                            let below = child.below();
                            child.signal_group(sys::SIGTERM);
                            let t = Instant::now();
                            while t.elapsed() < Duration::from_secs(30) && child.child.try_wait()?.is_none() {
                                std::thread::sleep(Duration::from_millis(100));
                            }
                            Group::kill_left(&below);
                            return Ok(Ok(Solve { status: None, exit: child.child.try_wait()?, timed_out, ran_on }));
                        }
                        // After the decision the rule is asked again only for a divergence; `ran_on` keeps it from asking SU2
                        // to finish a second time.
                        StopAction::Finish if !ran_on => {
                            if finish(&child) {
                                finishing = Some(Instant::now());
                            } else {
                                ran_on = true;
                                // Said at once: the case now runs to its iteration limit, which can be hours.
                                let case = dir.file_name().map_or_else(String::new, |n| n.to_string_lossy().into_owned());
                                eprintln!(
                                    "{}",
                                    crate::coded_line(
                                        "warning",
                                        &format!("aero.cfd: case {case}:"),
                                        &format!(
                                            "[IY-F530] the stop rule is met (at the check of iteration {}), but the SU2 processes cannot be found among the children of the MPI launcher; SU2 runs on to its end",
                                            h.rows.len()
                                        )
                                    )
                                );
                            }
                        }
                        StopAction::Finish => {}
                    }
                }
            }
        }
        std::thread::sleep(Duration::from_millis(100));
    }
}

/// The history a finished run is judged on and its verdict. With an early-stop `decision` (rows of the history then,
/// the verdict then): the history up to that row and that verdict, so that the rows SU2 runs on until it has finished cannot
/// overturn the decision the runner stopped it on. Without one: the whole history and `judge` of it.
fn judged_at_stop<V>(h: &History, decision: Option<(usize, V)>, judge: impl FnOnce(&History) -> V) -> (History, V) {
    match decision {
        Some((rows, v)) if rows >= 1 && rows <= h.rows.len() => (h.prefix(rows), v),
        _ => (h.clone(), judge(h)),
    }
}

/// Coefficients of a finished case: the body coefficients and, for RANS, the per-marker axial record.
type CaseCoeffs = (HistorySummary, BodyCoeffs, Option<BodyCoeffs6>, Option<AxialRecord>);

/// Body coefficients of a case from the last `window` rows of its history (the single place where the history
/// becomes [`BodyCoeffs`] / [`BodyCoeffs6`]). RANS: the axial coefficient is the wall marker (plus the base marker
/// with `rans_base = "cfd"`), averaged over the same rows as the totals; without marker columns it is the total.
fn coefficients_from_history(setup: &RunSetup, spec: &CaseSpec, h: &History, window: usize) -> std::result::Result<CaseCoeffs, String> {
    let s = summarize(h, window).ok_or("empty history")?;
    let mut su2 = Su2Coeffs::from_summary(&s, spec.alpha_deg).map_err(|e| e.to_string())?;
    let mut su26 = Su2Coeffs6::from_summary(&s).ok();
    let mut axial = None;
    if setup.opt.model == FlowModel::Rans {
        let m = MarkerCoeffs::from_history(h, window);
        let base = setup.opt.base_from_cfd();
        let (c, split) = su2.with_markers(&m, base);
        su2 = c;
        su26 = su26.map(|c6| c6.with_markers(&m, base).0);
        axial = Some(AxialRecord::from(&split));
    }
    let coeffs = BodyCoeffs::from_su2(&su2, setup.dims.length);
    // Half domain: the symmetry plane makes the side force and the roll / yaw moments meaningless (zero by symmetry).
    let coeffs6 = su26.map(|c| BodyCoeffs6::from_su2(&c)).map(|c| if setup.opt.symmetry { c.half_model() } else { c });
    if coeffs6.is_none() && (spec.is_roll() || setup.opt.general_table()) {
        return Err("[IY-F112] the history has no CFx, CFy, CFz, CMx, CMy, CMz columns (needed for sideslip, roll and general tables)".into());
    }
    Ok((s, coeffs, coeffs6, axial))
}

/// Warm start of a case: the neighbour's restart file and, for RANS, the reference peak of its chain.
#[derive(Debug, Clone)]
struct WarmStart {
    restart: PathBuf,
    reference: Option<ResidualPeak>,
    /// The cold-start peaks of all equations of the chain (from the neighbour's classification): the reference of
    /// the classification of this case. Empty for a neighbour stored without one.
    peaks: Reference,
}

pub use crate::history::{RANS_NU_DROP, RANS_RESIDUAL_ROWS, RANS_RHO_DROP, RANS_STALL_PROGRESS};
/// RANS limit cycle: density residual drop below the cold reference peak (orders).
pub const RANS_CYCLE_RHO_DROP: f64 = 2.0;
/// RANS y+ post-check: largest accepted 95th percentile of the wall y+ (resolved wall).
pub const RANS_YPLUS_P95_MAX: f64 = 3.0;
/// Body length / reference length when the mesh parameters do not give the body length.
const FALLBACK_LENGTH_RATIO: f64 = 15.0;

/// The reference peak a RANS final stage is judged against: the cold reference, raised to the run's own peaks
/// when those are higher (a warm start that jumps above its reference is judged against its own peak).
pub fn effective_reference(reference: ResidualPeak, h: &History) -> ResidualPeak {
    ResidualPeak { rho: reference.rho.max(h.residual_peak().unwrap_or(f64::NEG_INFINITY)), nu: reference.nu.max(h.nu_peak().unwrap_or(f64::NEG_INFINITY)) }
}

/// Outcome of the RANS acceptance rule.
#[derive(Debug, Clone, PartialEq)]
pub enum RansVerdict {
    /// Density residual [`RANS_RHO_DROP`] and SA residual [`RANS_NU_DROP`] orders below the reference peak, the
    /// coefficients flat ([`History::rans_coefficients_stable`]) and their extrapolated remaining change within the
    /// same tolerances ([`History::rans_trend_settled`]).
    Converged,
    /// Density residual [`RANS_CYCLE_RHO_DROP`] orders below the reference and the coefficients oscillating
    /// within [`History::limit_cycle`]: accepted, listed as unconverged, coefficients averaged over the window.
    LimitCycle,
    /// The residual has stalled ([`RANS_STALL_RHO_DROP`] orders or more below the reference, its median over the
    /// last window no lower than over the window before) while the coefficients are stationary over both windows:
    /// flat and without a trend that, followed over two such windows, leaves the tolerance. Accepted, listed as
    /// unconverged, with the spread of the forces (the text).
    Stalled(String),
    /// Not acceptable (the reason).
    Rejected(String),
}

/// RANS stalled residual: least density-residual drop below the reference (orders, median of the window).
pub const RANS_STALL_RHO_DROP: f64 = 0.5;

/// Median of the column `names` over rows `from..to` of `h`.
fn median_rows(h: &History, names: &[&str], from: usize, to: usize) -> Option<f64> {
    let c = h.col(names)?;
    let mut v: Vec<f64> = h.rows[from..to].iter().map(|r| r[c]).filter(|x| x.is_finite()).collect();
    if v.is_empty() {
        return None;
    }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    Some(v[v.len() / 2])
}

/// "`name` mean (inter-quartile range ...)" of the finite `values` (`None` when there is none).
fn spread_text(name: &str, values: impl Iterator<Item = f64>) -> Option<String> {
    let mut v: Vec<f64> = values.filter(|x| x.is_finite()).collect();
    if v.is_empty() {
        return None;
    }
    v.sort_by(f64::total_cmp);
    let mean = v.iter().sum::<f64>() / v.len() as f64;
    Some(format!("{name} {mean:.5} (inter-quartile range {:.2e})", v[3 * v.len() / 4] - v[v.len() / 4]))
}

/// Density residual of a stalled RANS run: the drop of the median over the last `window` rows below the reference
/// (orders) and the progress of that median from the window before (`None` with fewer than two windows of rows).
fn rans_stall_levels(h: &History, reference: ResidualPeak, window: usize) -> Option<(f64, f64)> {
    let n = h.rows.len();
    if window < 2 || n < 2 * window {
        return None;
    }
    let rho = ["rms[Rho]", "Res_Flow[0]", "rms[P]"];
    let now = median_rows(h, &rho, n - window, n)?;
    let before = median_rows(h, &rho, n - 2 * window, n - window)?;
    Some((effective_reference(reference, h).rho - now, before - now))
}

/// Density-residual drop of a RANS run below the reference (orders), from the largest residual of the last
/// [`RANS_RESIDUAL_ROWS`] rows: the drop [`RansVerdict::Converged`] and [`RansVerdict::LimitCycle`] are judged on.
pub fn rans_density_drop(h: &History, reference: ResidualPeak) -> Option<f64> {
    rans_worst_drop(h, effective_reference(reference, h).rho, &["rms[Rho]", "Res_Flow[0]", "rms[P]"])
}

/// `peak` minus the largest value of the column `names` over the last [`RANS_RESIDUAL_ROWS`] rows: a dip of a
/// chattering residual (e.g. while the CFL is cut) is no drop.
fn rans_worst_drop(h: &History, peak: f64, names: &[&str]) -> Option<f64> {
    let c = h.col(names)?;
    let v = h.rows[h.rows.len().saturating_sub(RANS_RESIDUAL_ROWS)..].iter().map(|r| r[c]).fold(f64::NEG_INFINITY, f64::max);
    v.is_finite().then_some(peak - v)
}

/// The density-residual drop the verdict of a RANS case rests on: the median drop of [`RansVerdict::Stalled`], else
/// [`rans_density_drop`].
pub fn rans_verdict_drop(h: &History, reference: ResidualPeak, window: usize, verdict: &RansVerdict) -> Option<f64> {
    match verdict {
        RansVerdict::Stalled(_) => rans_stall_levels(h, reference, window).map(|(d, _)| d),
        _ => rans_density_drop(h, reference),
    }
}

/// [`RansVerdict::Stalled`] check; the text gives the residual level and the spread of the forces.
fn rans_stalled(h: &History, reference: ResidualPeak, window: usize, kind: StabilityKind, length_ratio: f64) -> Option<String> {
    let n = h.rows.len();
    let (drop, progress) = rans_stall_levels(h, reference, window)?;
    if drop < RANS_STALL_RHO_DROP || progress > RANS_STALL_PROGRESS {
        return None;
    }
    if !(h.rans_coefficients_stable(2 * window, kind, length_ratio) && h.rans_trend_settled(2 * window, kind, length_ratio)) {
        return None;
    }
    let spread = |names: &[&str]| -> Option<String> {
        let c = h.col(names)?;
        spread_text(names[0], h.rows[n - 2 * window..].iter().map(|r| r[c]))
    };
    let forces: Vec<String> = [&["CFx", "CD"][..], &["CFz", "CL"][..]].iter().filter_map(|c| spread(c)).collect();
    Some(format!(
        "residual stalled {drop:.1} orders below the reference (median of the last {window} iterations), coefficients stationary over {} iterations: {}",
        2 * window,
        forces.join(", ")
    ))
}

/// Judges the final-stage history `h` of a RANS case against `reference` over the last `window` rows.
pub fn rans_verdict(h: &History, reference: ResidualPeak, window: usize, kind: StabilityKind, length_ratio: f64) -> RansVerdict {
    let r = effective_reference(reference, h);
    let rho = rans_density_drop(h, reference);
    let nu = rans_worst_drop(h, r.nu, &["rms[nu]", "rms[Nu_Tilde]", "rms[nu_tilde]"]);
    let flat = h.rans_coefficients_stable(window, kind, length_ratio);
    let stable = flat && h.rans_trend_settled(window, kind, length_ratio);
    if rho.is_some_and(|d| d >= RANS_RHO_DROP) && nu.is_some_and(|d| d >= RANS_NU_DROP) && stable {
        return RansVerdict::Converged;
    }
    if let Some(why) = rans_stalled(h, reference, window, kind, length_ratio) {
        return RansVerdict::Stalled(why);
    }
    if rho.is_some_and(|d| d >= RANS_CYCLE_RHO_DROP) && h.limit_cycle(window, kind, length_ratio) {
        return RansVerdict::LimitCycle;
    }
    RansVerdict::Rejected(format!(
        "density residual {:.1} and SA residual {:.1} orders below the cold reference peak (need {RANS_RHO_DROP} and {RANS_NU_DROP}), coefficients {}",
        rho.unwrap_or(f64::NAN),
        nu.unwrap_or(f64::NAN),
        if stable {
            "stable"
        } else if flat {
            "flat but still trending"
        } else if h.limit_cycle(window, kind, length_ratio) {
            "in a limit cycle"
        } else {
            "still changing"
        }
    ))
}

/// Body length / reference length: the body length from the mesh parameters (`params.json` next to the mesh of `mach`).
fn length_ratio(setup: &RunSetup, mach: f64) -> f64 {
    let p = setup.mesh_for(mach).file.with_file_name("params.json");
    std::fs::read_to_string(p)
        .ok()
        .and_then(|t| serde_json::from_str::<serde_json::Value>(&t).ok())
        .and_then(|v| v.get("length").and_then(|l| l.as_f64()))
        .filter(|l| *l > 0.0 && setup.dims.length > 0.0)
        .map_or(FALLBACK_LENGTH_RATIO, |l| l / setup.dims.length)
}

/// The circumstances [`classify`] needs for a case of this run: the stable window, the kind of case, the length ratio, the
/// cold-start peaks of the equations and, for Euler, the residual target. Post-run only: nothing here steers the solver.
fn assessed_run(setup: &RunSetup, spec: &CaseSpec, ratio: f64, reference: Reference, aborted_diverging: bool) -> Run {
    Run {
        window: setup.opt.stable_window,
        kind: StabilityKind::of(spec),
        length_ratio: ratio,
        reference,
        target: (setup.opt.model == FlowModel::Euler).then(|| setup.opt.residual_minval()),
        aborted_diverging,
        table_axial: None,
        zero_angle: None,
    }
}

/// Classification of the history a failed case left in its directory: the final stage, else the RANS startup stage;
/// `unknown` when SU2 wrote none. SU2 stopping by itself on a diverging solution (its log says so) is a divergence
/// whatever the history shows.
fn assess_failed(setup: &RunSetup, spec: &CaseSpec) -> Classification {
    let dir = spec.dir(&setup.work);
    let read = |name: &str| History::read(&dir.join(name)).ok().filter(|h| !h.rows.is_empty());
    let startup = read("history_startup.csv");
    let (h, log, reference) = match (read("history.csv"), startup) {
        (Some(h), s) => (h, "su2.log", s.as_ref().map(Reference::from_history).unwrap_or_default()),
        (None, Some(s)) => (s, "su2_startup.log", Reference::default()),
        (None, None) => return Classification::unknown("SU2 wrote no history"),
    };
    let aborted = su2_aborted_on_divergence(&dir.join(log));
    classify(&h, h.rows.len(), &assessed_run(setup, spec, length_ratio(setup, spec.mach), reference, aborted), &Criteria::default())
}

// ---------------------------------------------------------------------------------------------------------------------
// Stop rules and the outcome at the limit: functions of the history, so that the replay of recorded histories runs the
// product code.

/// Orders the density residual must have dropped below its peak for the Euler "practically converged" stop.
pub const EULER_PRACTICAL_DROP: f64 = 3.0;

/// The classification of the history so far is `converged` ([`classify`] of all its rows).
fn classified_converged(h: &History, run: &Run) -> bool {
    classify(h, h.rows.len(), run, &Criteria::default()).status == Status::Converged
}

/// What the Euler early stop looks at besides the history.
pub struct EulerStopRule<'a> {
    /// `stable_window`: rows of the settled and the flat checks.
    pub window: usize,
    pub min_iterations: usize,
    /// log10 of the residual target (`convergence`).
    pub minval: f64,
    pub kind: StabilityKind,
    pub length_ratio: f64,
    /// The circumstances the classification of the case is made in (the same `Run` as the post-run classification).
    pub run: &'a Run,
}

/// The Euler early stop before the classification is asked: the residual target reached (and at least `window` rows) or
/// practically converged (after `min_iterations`, the density residual [`EULER_PRACTICAL_DROP`] orders below its peak and
/// the coefficients flat over the window), each with the coefficient trend settled. `Some(reached)`: stop; `reached` says
/// which of the two it was.
pub fn euler_stop_candidate(h: &History, r: &EulerStopRule) -> Option<bool> {
    let reached = h.last_residual().is_some_and(|x| x <= r.minval) && h.rows.len() >= r.window;
    let practical =
        h.rows.len() >= r.min_iterations && h.residual_drop_from_peak().is_some_and(|d| d >= EULER_PRACTICAL_DROP) && h.coefficients_stable(r.window, r.kind);
    ((reached || practical) && h.euler_trend_settled(r.window, r.kind, r.length_ratio)).then_some(reached)
}

/// Why an Euler case was asked to finish ([`euler_decision`]).
#[derive(Debug, Clone, PartialEq)]
pub enum EulerDecision {
    /// The stop rule ([`euler_stop`]); `true` when the residual target was reached.
    Stop(bool),
    /// The stall stop: the residuals stopped falling and the coefficients are stationary over two windows; the case ends as
    /// not converged (the text says why).
    Stall(String),
}

/// The decision of an Euler case on the history `h`, if any; none before `min_iterations` rows. The stop rule ([`euler_stop`])
/// comes first. A history the classification calls `stalled` or `limit_cycle` (the residuals stopped falling) is then a stall stop when the coefficients are stationary over the last two windows (a solution that does not change any more): within
/// [`crate::history::EULER_TREND_FORCE`] of the force scale and [`crate::history::EULER_TREND_XCP`] body lengths in range and in
/// their change still to come ([`History::coefficients_tight`], [`History::trend_settled`]). Coefficients that keep
/// oscillating (the switching of the slope limiter) are no stall stop: such a case runs on, to the iteration limit if need be.
pub fn euler_decision(h: &History, r: &EulerStopRule) -> Option<EulerDecision> {
    let n = h.rows.len();
    if n < r.min_iterations.max(1) {
        return None;
    }
    if let Some(reached) = euler_stop(h, r) {
        return Some(EulerDecision::Stop(reached));
    }
    let c = classify(h, n, r.run, &Criteria::default());
    if !matches!(c.status, Status::Stalled | Status::LimitCycle) {
        return None;
    }
    let (tf, tx) = (crate::history::EULER_TREND_FORCE, crate::history::EULER_TREND_XCP);
    let w = 2 * r.window;
    (n >= w && h.coefficients_tight(w, r.kind, r.length_ratio, tf, tx) && h.trend_settled(w, r.kind, r.length_ratio, tf, tx))
        .then(|| EulerDecision::Stall(format!("classified {}: {}; the coefficients are stationary over the last {w} iterations", c.status.name(), c.reason)))
}

/// The Euler early stop: [`euler_stop_candidate`] and the classification of the history so far is `converged`. The
/// classifier takes the level of an equation as the largest residual of the last [`RANS_RESIDUAL_ROWS`] rows, so a residual
/// that has just crossed the target is not yet converged for it; the case runs on until it is (or to the limit).
pub fn euler_stop(h: &History, r: &EulerStopRule) -> Option<bool> {
    let reached = euler_stop_candidate(h, r)?;
    classified_converged(h, r.run).then_some(reached)
}

/// The first number of rows `n >= from` (and at least 1) of `h` for which the stop rule `rule` holds on the first `n` rows, with
/// its result. The runner looks at the history once a second and tries the rule on every row that came since its last look
/// (`from` is one more than the row count of that look), in order, so that a case is judged where the rule was first met and not
/// where a look happened to fall, also when the rule holds at one row and not at the next. `None` when it holds at no row of the
/// range.
pub fn first_row<T>(h: &History, from: usize, rule: impl Fn(&History) -> Option<T>) -> Option<(usize, T)> {
    (from.max(1)..=h.rows.len()).find_map(|n| rule(&h.prefix(n)).map(|v| (n, v)))
}

/// What becomes of a case that ended without an early stop (the iteration limit, a timeout, SU2's own stop at its residual
/// floor), from the classification of its history: `Ok` keeps it with that status (a `converged`, `stalled`, `limit_cycle`
/// or `unfinished` case has coefficients that the table can use and the quality map flags), `Err(reason)` fails it (a
/// `diverged` history, or one that cannot be judged: its coefficients are not usable). The coefficients of a kept case are
/// averaged over the last rows; whether they are finite is checked where they are taken.
pub fn limit_outcome(c: &Classification) -> std::result::Result<(), String> {
    match c.status {
        Status::Converged | Status::Unfinished | Status::Stalled | Status::LimitCycle => Ok(()),
        Status::Diverged => Err(format!("classified diverged: {}", c.reason)),
        Status::Unknown => Err(format!("classified unknown, the history cannot be judged: {}", c.reason)),
    }
}

/// How a RANS case ends, from its verdict and the classification of the history it is judged on.
#[derive(Debug, Clone, PartialEq)]
pub enum RansEnd {
    /// The verdict is `Converged` and the classification agrees (a stop on that verdict is made only when it does).
    Converged,
    /// The verdict is `LimitCycle`: accepted with the window average, listed as unconverged.
    LimitCycle,
    /// The verdict is `Stalled` (the text says how): accepted with the average of both windows, listed as unconverged.
    Stalled(String),
    /// Kept without meeting the acceptance rule: the verdict is `Rejected`, or `Converged` without the classification agreeing
    /// ([`limit_outcome`] keeps it). The text says why.
    Kept(String),
    /// Whatever the verdict says, the classification is `diverged` or `unknown` ([`limit_outcome`]): the coefficients are not
    /// usable and the case fails. The text gives the verdict and the classification.
    Unusable(String),
}

/// What the `verdict` of a RANS case and the classification `class` of the history make of it. `stopped`: the runner stopped the
/// case on a decision (a stop on a `Converged` verdict is made only when the classification is `converged`, a stall stop only
/// when it is neither `diverged` nor `unknown`: [`rans_stop`]). Every outcome but a confirmed `Converged` goes through
/// [`limit_outcome`], so a case classified `diverged` is never kept, whichever verdict ended it.
pub fn rans_end(verdict: RansVerdict, stopped: bool, class: &Classification) -> RansEnd {
    if matches!(verdict, RansVerdict::Converged) && (stopped || class.status == Status::Converged) {
        return RansEnd::Converged;
    }
    let why = match &verdict {
        RansVerdict::Rejected(why) | RansVerdict::Stalled(why) => why.clone(),
        RansVerdict::LimitCycle => "the forces oscillate within the limit-cycle tolerance".to_string(),
        RansVerdict::Converged => "the acceptance rule says converged, the classification does not".to_string(),
    };
    if let Err(c) = limit_outcome(class) {
        return RansEnd::Unusable(format!("{why}; {c}"));
    }
    match verdict {
        RansVerdict::Converged | RansVerdict::Rejected(_) => RansEnd::Kept(why),
        RansVerdict::LimitCycle => RansEnd::LimitCycle,
        RansVerdict::Stalled(why) => RansEnd::Stalled(why),
    }
}

/// Warning of a run that the runner asked to finish (or ended) when SU2 did not exit cleanly after it: its output files are
/// checked and whole, but a non-zero status or a kill says something went wrong at the end. `None` for a run that ended by itself.
fn finish_warning(run: &Solve) -> Option<String> {
    if run.status.is_some() {
        return None;
    }
    match run.exit {
        Some(st) if st.success() => None,
        Some(st) => Some(format!("[IY-F531] SU2 exited with {st} after it was asked to finish; its output files passed the checks")),
        None => Some(format!(
            "[IY-F531] SU2 was killed: it did not exit within {} s of the request to finish (or the time limit was reached without a process to ask); \
             its output files passed the checks, which cannot see a part of a restart file that was never written",
            finish_grace().as_secs()
        )),
    }
}

/// Warning of a case whose stop decision was taken at row `decided` but whose SU2 processes could not be told apart from their MPI
/// launcher: SU2 was left to run to its own end (`ended` rows) and the case is judged where the decision was taken.
fn ran_on_warning(decided: usize, ended: usize) -> String {
    format!(
        "[IY-F530] stopped at iteration {decided} by the stop rule, but the SU2 processes could not be found among the children of the MPI launcher to ask them to finish; \
         SU2 ran on to iteration {ended}. The case is judged at iteration {decided}; its restart and surface files are those of the end of the run"
    )
}

/// Warning of a case that is kept after the end of the run without the stop rule being met.
fn limit_warning(ended: &str, c: &Classification, window: usize) -> String {
    format!(
        "[IY-F529] not converged at the end of the run ({ended}): classified {}: {}; coefficients averaged over the last {window} iterations",
        c.status.name(),
        c.reason
    )
}

/// The cold-start peaks a RANS final stage is classified against: those of the cold start it descends from, raised to the
/// reference of the acceptance (itself raised to the peaks of the stage).
fn rans_levels(cold: &Reference, reference: ResidualPeak, h: &History) -> Reference {
    cold.clone().merged(&Reference::from_peak(effective_reference(reference, h)))
}

/// What the RANS early stop looks at besides the history.
pub struct RansStopRule<'a> {
    /// The reference peak of the acceptance (the cold start's, passed along the warm chain).
    pub reference: ResidualPeak,
    pub window: usize,
    pub min_iterations: usize,
    pub kind: StabilityKind,
    pub length_ratio: f64,
    /// The cold-start peaks of every equation of the chain.
    pub cold: &'a Reference,
    /// The circumstances of the classification, without the peaks (`reference` is set from `cold` and `reference`).
    pub run: &'a Run,
}

/// The RANS early stop before the classification is asked: from `min_iterations` on, the verdict of [`rans_verdict`] is
/// `Converged` or `Stalled`.
pub fn rans_stop_candidate(h: &History, r: &RansStopRule) -> Option<RansVerdict> {
    if h.rows.len() < r.min_iterations {
        return None;
    }
    match rans_verdict(h, r.reference, r.window, r.kind, r.length_ratio) {
        v @ (RansVerdict::Converged | RansVerdict::Stalled(_)) => Some(v),
        _ => None,
    }
}

/// The RANS early stop. A `Converged` verdict stops the case when the classification of the history so far is `converged`
/// as well; a `Stalled` verdict stops it (the case ends as not converged) unless that classification is `diverged` or
/// `unknown`: the stall stop waits, as the converged stop waits for `converged`, and the case runs on, to the iteration limit,
/// the time limit or SU2's own stop, where [`rans_end`] decides. A case that stalled while it looks diverged is a transient or a failure, and the
/// stop would only spend the iterations that tell which.
pub fn rans_stop(h: &History, r: &RansStopRule) -> Option<RansVerdict> {
    let v = rans_stop_candidate(h, r)?;
    let run = Run { reference: rans_levels(r.cold, r.reference, h), ..r.run.clone() };
    let status = classify(h, h.rows.len(), &run, &Criteria::default()).status;
    match v {
        RansVerdict::Converged => (status == Status::Converged).then_some(v),
        v => (!matches!(status, Status::Diverged | Status::Unknown)).then_some(v),
    }
}

/// Whether an SU2 restart file carries the SA variable (an Euler restart cannot seed a RANS case).
fn restart_has_turbulence(path: &Path) -> bool {
    use std::io::Read;
    let mut head = vec![0u8; 1 << 16];
    let n = std::fs::File::open(path).and_then(|mut f| f.read(&mut head)).unwrap_or(0);
    head[..n].windows(8).any(|w| w == b"Nu_Tilde")
}

/// 95th percentile of `Y_Plus` over the surface points of SU2's legacy-VTK surface file, without the base cap
/// (the points at the largest x: the flat base at `x = L`).
pub fn wall_yplus_p95(vtk: &str) -> Option<f64> {
    let mut lines = vtk.lines();
    let n: usize = lines.by_ref().find(|l| l.starts_with("POINTS"))?.split_whitespace().nth(1)?.parse().ok()?;
    let mut xyz = Vec::with_capacity(3 * n);
    for l in lines.by_ref() {
        xyz.extend(l.split_whitespace().filter_map(|t| t.parse::<f64>().ok()));
        if xyz.len() >= 3 * n {
            break;
        }
    }
    lines.by_ref().find(|l| l.split_whitespace().take(2).eq(["SCALARS", "Y_Plus"]))?;
    let mut y = Vec::with_capacity(n);
    for l in lines {
        if l.starts_with("LOOKUP_TABLE") {
            continue;
        }
        y.extend(l.split_whitespace().filter_map(|t| t.parse::<f64>().ok()));
        if y.len() >= n {
            break;
        }
    }
    if xyz.len() < 3 * n || y.len() < n || n == 0 {
        return None;
    }
    let x: Vec<f64> = (0..n).map(|k| xyz[3 * k]).collect();
    let (lo, hi) = x.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| (a.min(v), b.max(v)));
    let cut = hi - 1e-6 * (hi - lo).max(1e-12);
    let mut v: Vec<f64> = (0..n).filter(|&k| x[k] < cut && y[k].is_finite()).map(|k| y[k]).collect();
    if v.is_empty() {
        return None;
    }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    Some(v[((0.95 * v.len() as f64).ceil() as usize).clamp(1, v.len()) - 1])
}

/// Signal that killed SU2: from the exit status (a signal, or the shell convention `128 + n`) or from the MPI
/// launcher's report in the log ("... exited on signal 9 ...").
pub fn killing_signal(status: &std::process::ExitStatus, log: &str) -> Option<i32> {
    #[cfg(unix)]
    {
        use std::os::unix::process::ExitStatusExt;
        if let Some(sig) = status.signal() {
            return Some(sig);
        }
    }
    if let Some(c) = status.code().filter(|c| (129..=159).contains(c)) {
        return Some(c - 128);
    }
    log.lines().filter(|l| l.contains("on signal")).find_map(|l| {
        let rest = &l[l.find("on signal")? + "on signal".len()..];
        rest.split(|ch: char| !ch.is_ascii_digit()).find(|t| !t.is_empty())?.parse().ok()
    })
}

/// Estimated memory of one case at `mach` [bytes] from the statistics of its mesh (`mesh_stats.json` next to the mesh).
fn case_memory_estimate(setup: &RunSetup, mach: f64) -> Option<u64> {
    let t = std::fs::read_to_string(setup.mesh_for(mach).file.with_file_name("mesh_stats.json")).ok()?;
    let v: serde_json::Value = serde_json::from_str(&t).ok()?;
    let cells = v.get("cells")?.as_u64()? as usize;
    let nodes = v.get("nodes").and_then(|n| n.as_u64()).unwrap_or(0) as usize;
    Some(crate::case_memory_bytes_mesh(setup.opt.model, cells, nodes, setup.ranks.max(1)))
}

/// Failure reason of an SU2 run that exited unsuccessfully (`what`: "SU2" or "SU2 (first-order startup)"). A kill by a
/// signal is named, SIGKILL with the out-of-memory hint.
fn exit_message(setup: &RunSetup, mach: f64, what: &str, st: &std::process::ExitStatus, log: &Path) -> String {
    let text = std::fs::read_to_string(log).unwrap_or_default();
    let name = log.file_name().map_or(String::new(), |n| n.to_string_lossy().into_owned());
    match killing_signal(st, &text) {
        Some(9) => format!(
            "[IY-F120] {what} was killed by signal 9 (SIGKILL; most likely out of memory: about {} per case with {} ranks and {} concurrent cases; \
             lower parallel_cases or ranks_per_case); end of {name}:\n{}",
            case_memory_estimate(setup, mach).map_or("? GB".to_string(), |b| format!("{:.1} GB", b as f64 / 1e9)),
            setup.ranks,
            setup.parallel,
            tail(log, 8)
        ),
        Some(sig) => format!("[IY-F121] {what} was killed by signal {sig}; end of {name}:\n{}", tail(log, 8)),
        None => format!("[IY-F122] {what} exited with {st}; end of {name}:\n{}", tail(log, 8)),
    }
}

/// SU2 stopped because the residual exceeded its divergence limit or became non-finite.
fn su2_aborted_on_divergence(log: &Path) -> bool {
    let t = std::fs::read_to_string(log).unwrap_or_default();
    t.contains("SU2 has diverged") || t.contains("Residual > 10^20")
}

/// Relative path of a sibling case's restart file (SU2 aborts with "buffer overflow detected" on long paths).
fn restart_path(dir: &Path, p: &Path) -> String {
    match p.parent().and_then(|d| d.file_name()) {
        Some(case) if p.parent().and_then(|d| d.parent()) == dir.parent() => format!("../{}/restart.dat", case.to_string_lossy()),
        _ => p.display().to_string(),
    }
}

const CASE_FILES: [&str; 23] = [
    "history.csv",
    "history_startup.csv",
    "done.json",
    crate::case::FAILED,
    "surface_flow.csv",
    "surface_flow.vtk",
    "restart.dat",
    crate::su2cfg::STARTUP_RESTART,
    "case_cold.cfg",
    "su2_cold.log",
    "history_cold.csv",
    "case_startup_cold.cfg",
    "su2_startup_cold.log",
    "history_startup_cold.csv",
    "surface_flow_cold.csv",
    "surface_flow_cold.vtk",
    "done_cold.json",
    "case_warm.cfg",
    "su2_warm.log",
    "history_warm.csv",
    "surface_flow_warm.csv",
    "surface_flow_warm.vtk",
    "done_warm.json",
];

/// A failed case that carries the classification it failed on. `failed.json`, the table of cases and the report take the
/// classification of a failed case from its outcome: when the runner has none ([`Classification::is_blank`]), `run_all` classifies
/// the history the case left ([`assess_failed`]); that is a second judgement, made on the whole file and without the peaks of the
/// chain, which can differ from the one the message names.
fn failed_on(spec: CaseSpec, warm: bool, msg: String, class: Classification) -> CaseOutcome {
    CaseOutcome { spec, result: None, error: Some(msg), cached: false, warm, assessment: class }
}

/// Runs one case to completion (or failure). Returns `Err` only when cancelled.
fn run_case(setup: &RunSetup, i: usize, spec: CaseSpec, hash: &str, warm: Option<WarmStart>, tx: &mpsc::Sender<Event>) -> Result<CaseOutcome> {
    let dir = spec.dir(&setup.work);
    std::fs::create_dir_all(&dir)?;
    for f in CASE_FILES {
        let _ = std::fs::remove_file(dir.join(f));
    }
    crate::formulation::clear(&dir);
    if setup.opt.model == crate::config::FlowModel::Rans {
        return run_rans_case(setup, i, spec, hash, warm, true, tx);
    }
    let opt = setup.opt;
    let warm_flag = warm.is_some();
    // Cold-start peaks along the warm chain (only the classification uses them).
    let chain_peaks = warm.as_ref().map(|w| w.peaks.clone()).unwrap_or_default();
    let kind = StabilityKind::of(&spec);
    let fail = |msg: String| CaseOutcome { spec, result: None, error: Some(msg), cached: false, warm: warm_flag, assessment: Classification::default() };
    let mesh = setup.mesh_for(spec.mach).file.display().to_string();
    let t0 = Instant::now();
    let deadline = (opt.timeout_minutes > 0.0).then(|| t0 + Duration::from_secs_f64(opt.timeout_minutes * 60.0));
    let ratio = length_ratio(setup, spec.mach);
    // Post-run only for the solver; the stop rule asks the same classification (this `Run`) as the one stored.
    let run_of = assessed_run(setup, &spec, ratio, chain_peaks, false);
    // SU2 runs to a floor far below the target (see `su2cfg`), the slope limiter active in every iteration; the runner asks it
    // to finish (it writes the restart file of the warm starts and exits, see `solve`) on the first decision of
    // [`euler_decision`]: the stop rule ([`euler_stop`]), or the stall stop once the residuals stopped falling with stationary
    // coefficients.
    let rule =
        EulerStopRule { window: opt.stable_window, min_iterations: opt.min_iterations, minval: opt.residual_minval(), kind, length_ratio: ratio, run: &run_of };
    let files = CaseFiles { mesh, restart_from: warm.map(|w| restart_path(&dir, &w.restart)), ..Default::default() };
    let (run, decided) = match run_euler_stage(setup, i, spec, &dir, deadline, tx, &files, &rule)? {
        Ok(r) => r,
        Err(e) => return Ok(fail(e)),
    };
    judge_euler(setup, &spec, &dir, hash, warm_flag, t0, &run_of, &rule, run, decided)
}

/// A finished SU2 run of an Euler case and the decision it was asked to finish on (rows of its history then, the decision).
type EulerRun = (Solve, Option<(usize, EulerDecision)>);

/// Runs SU2 on `files` in the case directory `dir` (`case.cfg`, `su2.log`, `history.csv`) and asks it to finish on the first
/// decision of [`euler_decision`]. Returns the run and the decision (rows of its history then, the decision).
#[allow(clippy::too_many_arguments)]
fn run_euler_stage(
    setup: &RunSetup,
    i: usize,
    spec: CaseSpec,
    dir: &Path,
    deadline: Option<Instant>,
    tx: &mpsc::Sender<Event>,
    files: &CaseFiles,
    rule: &EulerStopRule,
) -> Result<std::result::Result<EulerRun, String>> {
    let decision: std::cell::RefCell<Option<(usize, EulerDecision)>> = std::cell::RefCell::new(None);
    // Row count of the last look at the history: the rule has been tried on every row up to it.
    let looked = std::cell::Cell::new(0usize);
    let stop = |h: &History| {
        // The first decision stands, also when SU2 cannot be asked to finish and runs on.
        if decision.borrow().is_some() {
            return StopAction::Finish;
        }
        // The rules are tried on every row that came since the last look, in order: the case is judged at the first row at which
        // one holds, wherever the looks fall.
        match first_row(h, looked.get() + 1, |p| euler_decision(p, rule)) {
            Some(d) => {
                *decision.borrow_mut() = Some(d);
                StopAction::Finish
            }
            None => {
                looked.set(h.rows.len());
                StopAction::Continue
            }
        }
    };
    let cfg = su2_config_case(setup.opt, &spec, &setup.dims, &setup.atm, files);
    let names = ("case.cfg", "su2.log", "history.csv");
    Ok(solve(setup, i, dir, names, &cfg, deadline, &stop, tx)?.map(|run| (run, decision.into_inner())))
}

/// Judges the run of an Euler case (`history.csv` in `dir`) and writes its `done.json`.
#[allow(clippy::too_many_arguments)]
fn judge_euler(
    setup: &RunSetup,
    spec: &CaseSpec,
    dir: &Path,
    hash: &str,
    warm: bool,
    t0: Instant,
    run_of: &Run,
    rule: &EulerStopRule,
    run: Solve,
    decided: Option<(usize, EulerDecision)>,
) -> Result<CaseOutcome> {
    let spec = *spec;
    let fail = |msg: String| CaseOutcome { spec, result: None, error: Some(msg), cached: false, warm, assessment: Classification::default() };
    let wall = t0.elapsed().as_secs_f64();
    let log = dir.join("su2.log");
    if let Some(st) = run.status {
        if !st.success() {
            return Ok(fail(exit_message(setup, spec.mach, "SU2", &st, &log)));
        }
    }
    note_multigrid(setup.opt, &log);
    // The files SU2 left are those of a write that was finished: a stop that cut one is an error of the case, not data.
    if let Err(e) = crate::outputs::check_case_outputs(dir, run.status.is_none()) {
        return Ok(fail(e));
    }
    let full = match History::read(&dir.join("history.csv")) {
        Ok(h) if !h.rows.is_empty() => h,
        _ => return Ok(fail(format!("[IY-F113] SU2 produced no history.csv; end of su2.log:\n{}", tail(&log, 8)))),
    };
    // Stopped by the runner: judged as decided (the stop rule: target reached, or practically converged; the stall stop); the
    // classification of the history at a stop-rule decision is `converged` by the rule.
    let (h, decision) = judged_at_stop(&full, decided.map(|(rows, d)| (rows, Some(d))), |_| None);
    let n = h.rows.len();
    let window = (n / 4).clamp(2, 100);
    let class = classify(&h, n, run_of, &Criteria::default());
    let stopped = matches!(decision, Some(EulerDecision::Stop(_)));
    let stall = match &decision {
        Some(EulerDecision::Stall(why)) => Some(why.clone()),
        _ => None,
    };
    let (reached, settled) = match decision {
        Some(EulerDecision::Stop(r)) => (r, true),
        _ => (h.last_residual().is_some_and(|r| r <= rule.minval), h.euler_trend_settled(rule.window.min(n).max(2), rule.kind, rule.length_ratio)),
    };
    // No stop-rule decision: the stall stop, the iteration limit, a timeout, or SU2's own stop at its residual floor. The
    // classification of the history decides whether the case is kept ([`limit_outcome`]).
    let ended = if run.timed_out {
        "timeout"
    } else if stall.is_some() {
        "stall stop"
    } else if n >= setup.opt.iterations {
        "iteration limit"
    } else {
        "SU2 convergence stop"
    };
    if !stopped {
        if let Err(why) = limit_outcome(&class) {
            // The case fails on this classification, which is also the one `failed.json` and the table of cases record.
            return Ok(failed_on(spec, warm, format!("[IY-F119] not converged ({ended}): {why}"), class));
        }
    }
    // Converged: the stop rule holds (at the end of the run: its conditions, the classification included). Anything else that
    // is kept is accepted with its coefficients averaged over the last rows (a stall stop: over the two windows it rests on).
    let converged = reached && settled && class.status == Status::Converged;
    let avg = if stall.is_some() { (2 * rule.window).min(n) } else { window };
    let mut warnings = Vec::new();
    warnings.extend(finish_warning(&run));
    if run.ran_on {
        warnings.push(ran_on_warning(n, full.rows.len()));
    }
    if let Some(why) = &stall {
        warnings.push(format!("[IY-F520] unconverged: {why}; coefficients averaged over the last {avg} iterations"));
    } else {
        if !stopped && !settled {
            warnings.push(format!(
                "[IY-F524] the coefficients still trend or oscillate at the end ({} iterations): their range over the last \
                 stable_window iterations or their change extrapolated from the residual decay exceeds {} % of the force scale \
                 (centre of pressure: {} body lengths); coefficients averaged over the last {window} iterations",
                n,
                100.0 * crate::history::EULER_TREND_FORCE,
                crate::history::EULER_TREND_XCP
            ));
        }
        if !stopped && !converged {
            warnings.push(limit_warning(ended, &class, window));
        }
    }
    let (s, coeffs, coeffs6, axial) = match coefficients_from_history(setup, &spec, &h, if converged { 1 } else { avg }) {
        Ok(c) => c,
        Err(e) => return Ok(fail(e)),
    };
    let first = h.col(&["rms[Rho]", "Res_Flow[0]", "rms[P]"]).map(|c| h.rows[0][c]);
    let result = CaseResult {
        input_hash: hash.to_string(),
        mach: spec.mach,
        alpha_deg: spec.alpha_deg,
        beta_deg: spec.beta_deg,
        roll_hat: spec.roll_hat,
        coeffs,
        coeffs6,
        iterations: summarize(&full, 1).map_or(s.iterations, |f| f.iterations),
        converged,
        residual_first: first,
        residual_last: h.last_residual(),
        wall_seconds: wall,
        reference_peak: None,
        limit_cycle: false,
        stalled: false,
        residual_drop: None,
        yplus_p95: None,
        axial,
        warnings,
        // Post-run assessment of the history up to the judged row. Every equation is measured from its peak in the cold
        // start the case descends from: its own history, or the chain's peaks when it restarts from a neighbour (a later stage:
        // the first stage of the case as well).
        convergence: class,
    };
    for w in &result.warnings {
        eprintln!("{}", crate::coded_line("warning", &format!("aero.cfd: case {}:", spec.dir_name()), w));
    }
    write_done(dir, &result)?;
    Ok(CaseOutcome { spec, result: Some(result), error: None, cached: false, warm, assessment: Classification::default() })
}

/// RANS case: cold start in two stages (first-order startup, then second order restarted from it) or, with a warm
/// start, the second-order stage only; a failed warm start is repeated cold unless `solve_cold_again` is `false` (the re-check of
/// a stall, [`recheck_stall`], which keeps the stalled result instead). A warm start that the divergence rule kills is first
/// run once more from the same restart with the CFL of the SA equation at [`crate::su2cfg::RANS_WARM_RETRY_TURB_CFL`] of the flow
/// CFL (IY-F551). Judged by [`rans_verdict`].
fn run_rans_case(
    setup: &RunSetup,
    i: usize,
    spec: CaseSpec,
    hash: &str,
    warm: Option<WarmStart>,
    solve_cold_again: bool,
    tx: &mpsc::Sender<Event>,
) -> Result<CaseOutcome> {
    run_rans_case_noted(setup, i, spec, hash, warm, solve_cold_again, &mut Vec::new(), tx)
}

/// [`run_rans_case`], with the notes of the case (the warnings that become those of its result, IY-F551 among them) handed out in
/// `notes`: a case that fails has no result to carry them, and the re-check of a cold stall keeps those of a re-solve that failed
/// with the cold result it keeps.
#[allow(clippy::too_many_arguments)]
fn run_rans_case_noted(
    setup: &RunSetup,
    i: usize,
    spec: CaseSpec,
    hash: &str,
    warm: Option<WarmStart>,
    solve_cold_again: bool,
    notes: &mut Vec<String>,
    tx: &mpsc::Sender<Event>,
) -> Result<CaseOutcome> {
    let dir = spec.dir(&setup.work);
    let opt = setup.opt;
    let kind = StabilityKind::of(&spec);
    let ratio = length_ratio(setup, spec.mach);
    let mesh = setup.mesh_for(spec.mach).file.display().to_string();
    let t0 = Instant::now();
    let deadline = (opt.timeout_minutes > 0.0).then(|| t0 + Duration::from_secs_f64(opt.timeout_minutes * 60.0));
    // Cold-start peaks of all equations along the warm chain (only the classification uses them).
    let chain_peaks = warm.as_ref().map(|w| w.peaks.clone()).unwrap_or_default();
    // Only a RANS restart with a known reference can seed the case (never an Euler solution).
    let mut warm = warm.and_then(|w| Some((w.reference?, w.restart))).filter(|(_, p)| restart_has_turbulence(p));
    if warm.is_none() && !solve_cold_again {
        return Ok(CaseOutcome {
            spec,
            result: None,
            error: Some("no restart file with the SA variable to start from".into()),
            cached: false,
            warm: true,
            assessment: Classification::default(),
        });
    }
    // A restart file of the other formulation (SI units or non-dimensional) is read by SU2 unscaled: never seed a case with it.
    if let Some((_, p)) = &warm {
        if let Err(why) = crate::formulation::check(p, opt) {
            if !solve_cold_again {
                return Ok(CaseOutcome {
                    spec,
                    result: None,
                    error: Some(format!("the restart file cannot start it: {why}")),
                    cached: false,
                    warm: true,
                    assessment: Classification::default(),
                });
            }
            notes.push(format!("[IY-F532] the warm start was not used ({why}); solved again from the freestream"));
            warm = None;
        }
    }
    // The warm start (reference and restart file) is consumed by the first pass: a copy is kept for the one repeat of a warm start that
    // the divergence rule kills, from the same restart, with the CFL of the SA equation reduced (IY-F551).
    let mut spare = warm.clone();
    let mut retried = false;
    // Cold start whose startup result can be reused (the conservative retry after a divergence).
    let mut startup: Option<ResidualPeak> = None;
    // Conservative settings: after a divergence of the startup (then for both stages) or of the second-order stage.
    let mut conservative = false;
    let mut startup_was_conservative = false;
    loop {
        let is_warm = warm.is_some();
        let fail = |msg: String| CaseOutcome { spec, result: None, error: Some(msg), cached: false, warm: is_warm, assessment: Classification::default() };
        let (reference, restart_from) = match (warm.take(), startup) {
            (Some((r, p)), _) => (r, restart_path(&dir, &p)),
            (None, Some(r)) => {
                // The startup result of this case, from an earlier attempt: its record is checked like any restart file. A
                // startup that is run here is written in the formulation of the case, so it is not checked again.
                if let Err(why) = crate::formulation::check(&dir.join(STARTUP_RESTART), opt) {
                    notes.push(format!("[IY-F532] the first-order startup restart was not used ({why}); the startup is run again"));
                    startup = None;
                    continue;
                }
                (r, STARTUP_RESTART.to_string())
            }
            (None, None) => {
                for f in CASE_FILES {
                    let _ = std::fs::remove_file(dir.join(f));
                }
                let files = CaseFiles { mesh: mesh.clone(), restart_from: None, stage: Stage::Startup, conservative, reduced_turb_cfl: false };
                let cfg = su2_config_case(opt, &spec, &setup.dims, &setup.atm, &files);
                let names = ("case_startup.cfg", "su2_startup.log", "history_startup.csv");
                crate::formulation::write_record(&dir.join(STARTUP_RESTART), opt)?;
                let stop = |h: &History| if h.rans_divergence().is_some() { StopAction::Now } else { StopAction::Continue };
                let run = match solve(setup, i, &dir, names, &cfg, deadline, &stop, tx)? {
                    Ok(r) => r,
                    Err(e) => return Ok(fail(e)),
                };
                let log = dir.join("su2_startup.log");
                // Diverged: stopped by the runner, or SU2 aborted on its own ("Residual > 10^20", non-finite values).
                let killed = run.status.as_ref().is_some_and(|st| killing_signal(st, &std::fs::read_to_string(&log).unwrap_or_default()).is_some());
                let diverged = History::read(&dir.join("history_startup.csv")).ok().and_then(|h| h.rans_divergence()).or_else(|| {
                    (run.status.is_some_and(|st| !st.success()) && !killed && su2_aborted_on_divergence(&log))
                        .then(|| "SU2 stopped on a residual above 1e20".to_string())
                });
                if let Some(why) = diverged {
                    if !conservative {
                        notes.push(format!(
                            "[IY-F526] the first-order startup diverged ({why}); repeated once with the adaptive CFL capped at {} instead of {} \
                             (the SA equation stays at {} of the flow CFL); the second-order stage keeps these settings",
                            crate::su2cfg::RANS_CONSERVATIVE_CFL_FACTOR * opt.cfl,
                            crate::su2cfg::RANS_CFL_MAX_FACTOR * opt.cfl,
                            crate::su2cfg::RANS_CONSERVATIVE_TURB_CFL
                        ));
                        conservative = true;
                        continue;
                    }
                    return Ok(fail(format!("[IY-F114] the first-order startup diverged twice (the second time with conservative settings): {why}")));
                }
                if let Some(st) = run.status.filter(|s| !s.success()) {
                    return Ok(fail(exit_message(setup, spec.mach, "SU2 (first-order startup)", &st, &log)));
                }
                if run.timed_out {
                    return Ok(fail("[IY-F119] not converged (timeout during the first-order startup)".into()));
                }
                let h = History::read(&dir.join("history_startup.csv")).ok().filter(|h| !h.rows.is_empty());
                let Some(r) = h.as_ref().and_then(|h| Some(ResidualPeak { rho: h.residual_peak()?, nu: h.nu_peak()? })) else {
                    return Ok(fail(format!(
                        "[IY-F115] the first-order startup produced no density and SA residuals; end of su2_startup.log:\n{}",
                        tail(&log, 8)
                    )));
                };
                if !dir.join(STARTUP_RESTART).exists() {
                    return Ok(fail(format!("[IY-F116] the first-order startup wrote no {STARTUP_RESTART}")));
                }
                // The second-order stage starts from it: a restart that was cut is an error, not a start.
                if let Err(e) = crate::outputs::check_outputs(&dir, STARTUP_RESTART, false) {
                    return Ok(fail(e));
                }
                startup = Some(r);
                startup_was_conservative = conservative;
                (r, STARTUP_RESTART.to_string())
            }
        };
        let files = CaseFiles { mesh: mesh.clone(), restart_from: Some(restart_from), stage: Stage::Final, conservative, reduced_turb_cfl: is_warm && retried };
        crate::formulation::write_record(&dir.join("restart.dat"), opt)?;
        let cfg = su2_config_case(opt, &spec, &setup.dims, &setup.atm, &files);
        // Stop when converged, or early when the solution diverges (instead of running into the iteration limit). A
        // `Converged` verdict stops the case once the classification of the history so far is `converged` as well, a
        // `Stalled` one unless that classification is `diverged` or `unknown` ([`rans_stop`]). The decision (rows then, verdict) is what the case is judged on (see
        // `judged_at_stop`).
        let decision: std::cell::RefCell<Option<(usize, RansVerdict)>> = std::cell::RefCell::new(None);
        // The cold-start peaks of the chain the stage descends from (its own first-order stage, or the neighbour's).
        let cold = if is_warm {
            chain_peaks.clone()
        } else {
            History::read(&dir.join("history_startup.csv")).ok().map(|s| Reference::from_history(&s)).unwrap_or_default()
        };
        let run_of = assessed_run(setup, &spec, ratio, Reference::default(), false);
        let rule =
            RansStopRule { reference, window: opt.stable_window, min_iterations: opt.min_iterations, kind, length_ratio: ratio, cold: &cold, run: &run_of };
        // Row count of the last look at the history: the rule has been tried on every row up to it.
        let looked = std::cell::Cell::new(0usize);
        let stop = |h: &History| {
            if h.rans_divergence().is_some() {
                return StopAction::Now;
            }
            // The first decision stands, also when SU2 cannot be asked to finish and runs on.
            if decision.borrow().is_some() {
                return StopAction::Finish;
            }
            // The rule is tried on every row that came since the last look, in order: the case is judged at the first row at which
            // it holds, wherever the looks fall.
            match first_row(h, looked.get() + 1, |p| rans_stop(p, &rule)) {
                Some(first) => {
                    *decision.borrow_mut() = Some(first);
                    StopAction::Finish
                }
                None => {
                    looked.set(h.rows.len());
                    StopAction::Continue
                }
            }
        };
        let run = match solve(setup, i, &dir, ("case.cfg", "su2.log", "history.csv"), &cfg, deadline, &stop, tx)? {
            Ok(r) => r,
            Err(e) => return Ok(fail(e)),
        };
        let log = dir.join("su2.log");
        let retry = |why: String, notes: &mut Vec<String>| {
            notes.push(format!("[IY-F525] the warm start failed ({why}); solved again from the freestream"));
        };
        if let Some(why) = History::read(&dir.join("history.csv")).ok().and_then(|h| h.rans_divergence()) {
            crate::formulation::remove_restart(&dir.join("restart.dat"));
            // Once: the same warm start again from the same restart, the CFL of the SA equation reduced. When that is killed too, a case
            // that may be solved again goes to the freestream (IY-F525) and a re-solve is given up.
            if is_warm && !retried {
                retried = true;
                notes.push(format!(
                    "[IY-F551] the warm start diverged ({why}); solved again from the same restart with the CFL of the SA equation at {} of the flow CFL",
                    crate::su2cfg::RANS_WARM_RETRY_TURB_CFL
                ));
                warm = spare.take();
                continue;
            }
            if is_warm && !solve_cold_again {
                return Ok(fail(format!("diverged: {why}")));
            }
            if is_warm {
                retry(format!("diverged: {why}"), notes);
                continue;
            }
            if !conservative {
                notes.push(format!(
                    "[IY-F527] the second-order stage diverged ({why}); repeated once from the first-order solution with the adaptive CFL capped at {} \
                     instead of {} and the SA equation at {} of the flow CFL instead of 1",
                    crate::su2cfg::RANS_CONSERVATIVE_CFL_FACTOR * opt.cfl,
                    crate::su2cfg::RANS_CFL_MAX_FACTOR * opt.cfl,
                    crate::su2cfg::RANS_CONSERVATIVE_TURB_CFL
                ));
                conservative = true;
                continue;
            }
            if startup_was_conservative {
                return Ok(fail(format!(
                    "[IY-F117] the second-order stage diverged with the conservative settings of the repeated first-order startup: {why}"
                )));
            }
            return Ok(fail(format!("[IY-F118] diverged twice (the second time with conservative settings): {why}")));
        }
        if let Some(st) = run.status.filter(|s| !s.success()) {
            let msg = exit_message(setup, spec.mach, "SU2", &st, &log);
            if solve_cold_again && is_warm && !run.timed_out && killing_signal(&st, &std::fs::read_to_string(&log).unwrap_or_default()).is_none() {
                retry(format!("SU2 exited with {st}"), notes);
                continue;
            }
            return Ok(fail(msg));
        }
        note_multigrid(opt, &log);
        // The files SU2 left are those of a write that was finished: a stop that cut one is an error of the case, not data.
        if let Err(e) = crate::outputs::check_case_outputs(&dir, run.status.is_none()) {
            return Ok(fail(e));
        }
        let full = match History::read(&dir.join("history.csv")) {
            Ok(h) if !h.rows.is_empty() => h,
            _ => return Ok(fail(format!("[IY-F113] SU2 produced no history.csv; end of su2.log:\n{}", tail(&log, 8)))),
        };
        let judge = |h: &History| rans_verdict(h, reference, opt.stable_window.min(h.rows.len()).max(2), kind, ratio);
        let stopped = decision.borrow().is_some();
        let (h, verdict) = judged_at_stop(&full, decision.take(), judge);
        let window = opt.stable_window.min(h.rows.len()).max(2);
        let drop = rans_verdict_drop(&h, reference, window, &verdict);
        // The classification of the judged history, with the peaks of the cold start the stage descends from.
        let class = classify(&h, h.rows.len(), &Run { reference: rans_levels(&cold, reference, &h), ..run_of.clone() }, &Criteria::default());
        let ended = if run.timed_out {
            "timeout"
        } else if stopped {
            "early stop"
        } else if h.rows.len() >= opt.iterations {
            "iteration limit"
        } else {
            "SU2 convergence stop"
        };
        // What the verdict and the classification make of the case ([`rans_end`]): a classification of `diverged` or `unknown`
        // fails it whatever the verdict (a warm start is solved again cold first, as when its verdict is `Rejected`).
        let rejected = matches!(verdict, RansVerdict::Rejected(_));
        let end = rans_end(verdict, stopped, &class);
        if solve_cold_again && is_warm && !run.timed_out && (rejected || matches!(end, RansEnd::Unusable(_))) {
            let (RansEnd::Kept(why) | RansEnd::Unusable(why)) = end else { unreachable!("a rejected verdict is kept or unusable") };
            retry(why, notes);
            continue;
        }
        let (limit_cycle, stalled, kept) = match end {
            RansEnd::Converged => (false, None, false),
            RansEnd::LimitCycle => (true, None, false),
            RansEnd::Stalled(why) => (true, Some(why), false),
            RansEnd::Kept(_) => (false, None, true),
            // The case fails on this classification, which is also the one `failed.json` and the table of cases record.
            RansEnd::Unusable(why) => return Ok(failed_on(spec, is_warm, format!("[IY-F119] not converged ({ended}): {why}"), class)),
        };
        // Stalled: averaged over both windows of the check.
        let avg = if stalled.is_some() { (2 * window).min(h.rows.len()) } else { window };
        let (s, coeffs, coeffs6, axial) = match coefficients_from_history(setup, &spec, &h, if limit_cycle || kept { avg } else { 1 }) {
            Ok(c) => c,
            Err(e) => return Ok(fail(e)),
        };
        let mut warnings = notes.clone();
        warnings.extend(finish_warning(&run));
        if run.ran_on {
            warnings.push(ran_on_warning(h.rows.len(), full.rows.len()));
        }
        if let Some(why) = &stalled {
            warnings.push(format!("[IY-F520] unconverged: {why}; coefficients averaged over the last {avg} iterations"));
        } else if limit_cycle {
            warnings.push(format!("[IY-F521] limit cycle: coefficients averaged over the last {window} iterations"));
        } else if kept {
            warnings.push(limit_warning(ended, &class, avg));
        }
        let yplus = std::fs::read_to_string(dir.join("surface_flow.vtk")).ok().as_deref().and_then(wall_yplus_p95);
        match yplus {
            Some(y) if !opt.wall_function() && y > RANS_YPLUS_P95_MAX => warnings.push(format!(
                "[IY-F522] wall y+ P95 = {y:.2} exceeds {RANS_YPLUS_P95_MAX} (target yplus = {}): the first cell is too thick for the resolved wall",
                opt.yplus
            )),
            Some(_) => {}
            None => warnings.push("[IY-F523] wall y+ not checked: no Y_Plus in surface_flow.vtk".into()),
        }
        for w in &warnings {
            eprintln!("{}", crate::coded_line("warning", &format!("aero.cfd: case {}:", spec.dir_name()), w));
        }
        let result = CaseResult {
            input_hash: hash.to_string(),
            mach: spec.mach,
            alpha_deg: spec.alpha_deg,
            beta_deg: spec.beta_deg,
            roll_hat: spec.roll_hat,
            coeffs,
            coeffs6,
            iterations: summarize(&full, 1).map_or(s.iterations, |f| f.iterations),
            converged: !limit_cycle && !kept,
            residual_first: h.col(&["rms[Rho]", "Res_Flow[0]", "rms[P]"]).map(|c| h.rows[0][c]),
            residual_last: h.last_residual(),
            wall_seconds: t0.elapsed().as_secs_f64(),
            reference_peak: Some(effective_reference(reference, &h)),
            limit_cycle,
            stalled: stalled.is_some(),
            residual_drop: drop,
            yplus_p95: yplus,
            axial,
            warnings,
            // Post-run assessment of the final stage up to the judged row. Every equation is measured from its peak in
            // the cold start this case descends from (its own first-order stage, or the chain's), the density and SA
            // equations from the reference of the acceptance.
            convergence: class,
        };
        write_done(&dir, &result)?;
        crate::formulation::remove_restart(&dir.join(STARTUP_RESTART));
        return Ok(CaseOutcome { spec, result: Some(result), error: None, cached: false, warm: is_warm, assessment: Classification::default() });
    }
}

/// Cause 1 of the RANS stalls: a case started from the freestream (its startup history is in `dir`) whose verdict was a stall with
/// the density residual short of [`RANS_RHO_DROP`] below the peak of its own startup ([`cold_stall_drop`]), sideslip 0, no roll,
/// not checked yet. The reference of a cold case lies only 2-3 orders above the floor of the second-order stage, so it cannot
/// converge by the rule although its coefficients are those a warm start reaches; [`recheck_stall`] checks that.
fn cold_stall(o: &CaseOutcome, dir: &Path) -> bool {
    let Some(r) = o.result.as_ref() else { return false };
    o.spec.beta_deg == 0.0
        && o.spec.roll_hat == 0.0
        && r.stalled
        && !r.converged
        && dir.join("history_startup.csv").exists()
        && !rechecked(r)
        && cold_stall_drop(r, dir).is_some_and(|d| d < RANS_RHO_DROP)
}

/// Whether the result carries the verdict of a re-check ([`recheck_stall`]).
fn rechecked(r: &CaseResult) -> bool {
    r.warnings.iter().any(|w| w.starts_with("[IY-F535]") || w.starts_with("[IY-F536]"))
}

/// Whether the outcome `o` (its run in `dir`) is a stall that `mode` solves again from a converged neighbour and that has not been
/// checked yet: a cold stall ([`cold_stall`]), and with [`RecheckStalls::Any`] every stall of a case at sideslip 0 without roll.
fn stall_to_recheck(o: &CaseOutcome, dir: &Path, mode: RecheckStalls) -> bool {
    cold_stall(o, dir)
        || (mode == RecheckStalls::Any
            && o.spec.beta_deg == 0.0
            && o.spec.roll_hat == 0.0
            && o.result.as_ref().is_some_and(|r| r.stalled && !r.converged && !rechecked(r)))
}

/// The density drop below the reference that kept a stalled RANS case in `dir` from converging: the smaller of the median drop of
/// its Stalled verdict (`residual_drop`) and the drop of the largest residual of the last rows that the Converged verdict needs
/// ([`rans_density_drop`] of its `history.csv` against its `reference_peak`). The median can clear 3 orders while that does not.
fn cold_stall_drop(r: &CaseResult, dir: &Path) -> Option<f64> {
    let level = r.reference_peak.and_then(|p| History::read(&dir.join("history.csv")).ok().and_then(|h| rans_density_drop(&h, p)));
    [r.residual_drop, level].into_iter().flatten().reduce(f64::min)
}

/// The converged case of the Mach number of case `c` nearest to it in angle of attack (sideslip 0, no roll); of two at the same
/// distance, the one at the larger angle.
fn converged_neighbour(cases: &[CaseSpec], outcomes: &[Option<CaseOutcome>], c: usize) -> Option<usize> {
    let a = cases[c];
    (0..cases.len())
        .filter(|&j| j != c && cases[j].mach == a.mach && cases[j].beta_deg == 0.0 && cases[j].roll_hat == 0.0)
        .filter(|&j| outcomes[j].as_ref().and_then(|o| o.result.as_ref()).is_some_and(|r| r.converged))
        .min_by(|&x, &y| {
            (cases[x].alpha_deg - a.alpha_deg)
                .abs()
                .total_cmp(&(cases[y].alpha_deg - a.alpha_deg).abs())
                .then(cases[y].alpha_deg.total_cmp(&cases[x].alpha_deg))
        })
}

/// Files of the cold run of a case that is solved again from its neighbour ([`recheck_stall`]), and the names they are kept under.
const COLD_FILES: [(&str, &str); 9] = [
    ("case.cfg", "case_cold.cfg"),
    ("su2.log", "su2_cold.log"),
    ("history.csv", "history_cold.csv"),
    ("case_startup.cfg", "case_startup_cold.cfg"),
    ("su2_startup.log", "su2_startup_cold.log"),
    ("history_startup.csv", "history_startup_cold.csv"),
    ("surface_flow.csv", "surface_flow_cold.csv"),
    ("surface_flow.vtk", "surface_flow_cold.vtk"),
    ("done.json", "done_cold.json"),
];

/// Files of the stalled run of a warm start that is solved again from its neighbour (`recheck_stalls = "any"`), and the names they
/// are kept under.
const STALLED_FILES: [(&str, &str); 6] = [
    ("case.cfg", "case_stalled.cfg"),
    ("su2.log", "su2_stalled.log"),
    ("history.csv", "history_stalled.csv"),
    ("surface_flow.csv", "surface_flow_stalled.csv"),
    ("surface_flow.vtk", "surface_flow_stalled.vtk"),
    ("done.json", "done_stalled.json"),
];

/// Files of a re-solve that is not taken, kept for the record.
const WARM_FILES: [(&str, &str); 6] = [
    ("case.cfg", "case_warm.cfg"),
    ("su2.log", "su2_warm.log"),
    ("history.csv", "history_warm.csv"),
    ("surface_flow.csv", "surface_flow_warm.csv"),
    ("surface_flow.vtk", "surface_flow_warm.vtk"),
    ("done.json", "done_warm.json"),
];

/// The names the files of the stalled run of a re-check are kept under: [`COLD_FILES`] for a cold start, [`STALLED_FILES`] for a
/// warm one.
fn stalled_files(cold: bool) -> &'static [(&'static str, &'static str)] {
    if cold {
        &COLD_FILES
    } else {
        &STALLED_FILES
    }
}

/// The name `done.json` of a run is kept under in `names`.
fn kept_done(names: &[(&'static str, &'static str)]) -> &'static str {
    names.iter().find(|(from, _)| *from == "done.json").map(|&(_, to)| to).expect("the files of a run include done.json")
}

/// Renames the files of a finished run of a case to the names they are kept under (a file the run did not write is skipped).
fn keep_stage_files(dir: &Path, names: &[(&str, &str)]) -> Result<()> {
    for (from, to) in names {
        if dir.join(from).exists() {
            std::fs::rename(dir.join(from), dir.join(to)).with_context(|| format!("cannot keep {from} of {} as {to}", dir.display()))?;
        }
    }
    Ok(())
}

/// Gives the kept files of a run their names back.
fn restore_stage_files(dir: &Path, names: &[(&str, &str)]) -> Result<()> {
    for (from, to) in names {
        if dir.join(to).exists() {
            std::fs::rename(dir.join(to), dir.join(from)).with_context(|| format!("cannot restore {from} of {}", dir.display()))?;
        }
    }
    Ok(())
}

/// Whether the body coefficients `b` agree with `a` within the RANS tolerances of [`History::rans_coefficients_stable`]: the axial
/// and normal force within [`crate::history::RANS_FORCE_DRIFT`] of the force scale (the larger of `|CA|` and `|CN|` of `a`) plus
/// 1e-5, the centre of pressure within [`crate::history::RANS_XCP_DRIFT`] body lengths (`body_length` in metres), or the moment
/// within the force tolerance times the body length where `CN` is too small to define it. The normal force and moment of an
/// angle-0 case of a mirror or offset table (`zero_angle`, [`offset_partner`]) are judged on the
/// case at the smallest positive angle: the normal force within the force tolerance of its force scale, the moment within the
/// centre-of-pressure tolerance times its `|CN|`; when the table does not read them (`normal_read = false`, [`normal_read`]), the
/// axial force alone is compared. The text gives the differences, those not compared as well.
fn coefficients_agree(a: &BodyCoeffs, b: &BodyCoeffs, body_length: f64, zero_angle: Option<ZeroAngleScale>, normal_read: bool) -> (bool, String) {
    let scale = a.ca.abs().max(a.cn.abs());
    let tol = crate::history::RANS_FORCE_DRIFT * scale + 1e-5;
    let (dca, dcn) = ((b.ca - a.ca).abs(), (b.cn - a.cn).abs());
    let pct = |d: f64| 100.0 * d / scale.max(1e-12);
    if let Some(z) = zero_angle {
        let tol_cn = crate::history::RANS_FORCE_DRIFT * z.force + 1e-5;
        let (dm, limit) = ((b.mom - a.mom).abs(), crate::history::RANS_XCP_DRIFT * body_length * z.cn);
        // The normal force and the moment: "CN by <rest>" when compared, "CN differs by <rest>" when not.
        let rest = format!(
            "{:.2} % of the force scale of the case at the smallest positive angle, the moment by {dm:.2e} m (limit {limit:.2e} m, {} body \
             lengths of the centre of pressure there)",
            100.0 * dcn / z.force.max(1e-12),
            crate::history::RANS_XCP_DRIFT
        );
        if !normal_read {
            let text = format!(
                "CA differs by {:.2} % of the force scale; the table does not read the normal force and moment of this case (every \
                 angle of its Mach number has a result at both signs), so they are not compared: CN differs by {rest}",
                pct(dca)
            );
            return (dca <= tol, text);
        }
        return (dca <= tol && dcn <= tol_cn && dm <= limit, format!("CA differs by {:.2} % of the force scale, CN by {rest}", pct(dca)));
    }
    let mut ok = dca <= tol && dcn <= tol;
    let mut text = format!("CA differs by {:.2} % of the force scale, CN by {:.2} %", pct(dca), pct(dcn));
    if a.cn.abs() > 20.0 * tol && b.cn.abs() > 20.0 * tol {
        let dx = (b.mom / b.cn - a.mom / a.cn).abs() / body_length;
        ok = ok && dx <= crate::history::RANS_XCP_DRIFT;
        text += &format!(", the centre of pressure by {dx:.4} body lengths");
    } else {
        let (dm, limit) = ((b.mom - a.mom).abs(), tol * body_length);
        ok = ok && dm <= limit;
        text += &format!(", the moment by {dm:.2e} m (limit {limit:.2e} m)");
    }
    (ok, text)
}

/// Whether the table built from the outcomes `local` reads the normal force and moment of the angle-0 case `c`: always for another
/// case and with `recheck_match = "full"` (which compares them whatever the table reads); otherwise as the table of the options
/// builds it ([`crate::table::zero_angle_normal_read`] for the axisymmetric table, [`crate::general::zero_angle_normal_read`] for
/// the general one), from the results present.
fn normal_read(opt: &CfdOptions, cases: &[CaseSpec], local: &[Option<CaseOutcome>], c: usize) -> bool {
    let a = cases[c];
    if opt.recheck_match == RecheckMatch::Full || a.alpha_deg != 0.0 || a.beta_deg != 0.0 || a.is_roll() {
        return true;
    }
    let result = |j: usize| local[j].as_ref().and_then(|o| o.result.as_ref());
    let same = |j: usize| cases[j].mach == a.mach && !cases[j].is_roll();
    if opt.general_table() {
        let points: Vec<crate::general::SolvedPoint6> = (0..cases.len())
            .filter(|&j| same(j))
            .map(|j| crate::general::SolvedPoint6 {
                mach: a.mach,
                alpha_deg: cases[j].alpha_deg,
                beta_deg: cases[j].beta_deg,
                coeffs: result(j).and_then(|r| r.coeffs6),
            })
            .collect();
        crate::general::zero_angle_normal_read(&points, a.mach, opt.shape(), opt.alpha_mode)
    } else {
        let points: Vec<SolvedPoint> = (0..cases.len())
            .filter(|&j| same(j) && cases[j].beta_deg == 0.0)
            .map(|j| SolvedPoint { mach: a.mach, alpha_deg: cases[j].alpha_deg, coeffs: result(j).map(|r| r.coeffs) })
            .collect();
        crate::table::zero_angle_normal_read(&points, opt.alpha_mode, a.mach)
    }
}

/// The head of the verdict of the re-check of the stalled result `r` (its run in `dir`, read before its files are renamed) from the
/// converged case `nb`: the drop of a cold stall short of the peak of its startup ([`cold_stall`]), or the start that stalled.
fn recheck_head(r: &CaseResult, dir: &Path, cold: bool, nb: &str) -> String {
    match cold.then(|| cold_stall_drop(r, dir)).flatten() {
        Some(d) if d < RANS_RHO_DROP => format!(
            "the cold start stalled {d:.1} orders below the peak of its startup (a converged case needs {RANS_RHO_DROP}); solved again from \
             the converged case {nb}"
        ),
        _ => format!("the {} start stalled; solved again from the converged case {nb}", if cold { "cold" } else { "warm" }),
    }
}

/// The verdict of a re-check: `Ok` with the differences when the re-solve `again` (or the error of a re-solve that left no result)
/// is taken in place of the stalled result, `Err` with the reason when it is not. It is taken when it converged by the rules and its
/// coefficients agree with the stalled ones ([`coefficients_agree`]); the re-solve of a warm start only with `recheck_stalls =
/// "any"`.
#[allow(clippy::too_many_arguments)]
fn recheck_verdict(
    setup: &RunSetup,
    spec: CaseSpec,
    stalled: &CaseResult,
    again: std::result::Result<&CaseResult, &str>,
    cold: bool,
    zero_angle: Option<ZeroAngleScale>,
    normal_read: bool,
) -> std::result::Result<String, String> {
    if !cold && setup.opt.recheck_stalls != RecheckStalls::Any {
        return Err("recheck_stalls = \"cold\" does not take the re-solve of a warm start".into());
    }
    let body_length = length_ratio(setup, spec.mach) * setup.dims.length;
    match again {
        Ok(r) if r.converged && r.convergence.status == Status::Converged => {
            match coefficients_agree(&stalled.coeffs, &r.coeffs, body_length, zero_angle, normal_read) {
                (true, diff) => Ok(diff),
                (false, diff) => Err(format!("the re-solve converged, but {diff}, beyond the tolerances of 0.5 % of the force scale and 0.002 body lengths")),
            }
        }
        Ok(r) => Err(format!("the re-solve did not converge (classified {}: {})", r.convergence.status.name(), r.convergence.reason)),
        Err(e) => Err(format!("the re-solve failed: {e}")),
    }
}

/// The warning of the verdict of a re-check: IY-F535 when the re-solve is taken, IY-F536 when the stalled result is kept.
fn verdict_warning(head: &str, verdict: &std::result::Result<String, String>, cold: bool) -> String {
    match verdict {
        Ok(diff) => format!("[IY-F535] {head}: converged; {diff} (tolerances 0.5 % of the force scale and 0.002 body lengths)"),
        Err(why) => format!("[IY-F536] {head}: {why}; the {} result is kept", if cold { "cold" } else { "stalled" }),
    }
}

fn warn_case(spec: &CaseSpec, w: &str) {
    eprintln!("{}", crate::coded_line("warning", &format!("aero.cfd: case {}:", spec.dir_name()), w));
}

/// The re-check of a stall ([`stall_to_recheck`]): case `i` is solved again as a warm start from the restart of its converged
/// neighbour `nb`, with the normal rules (its reference is the cold reference of the chain raised to its own peak, as for any warm
/// start) and without a cold retry; a re-solve that the divergence rule kills is run once more from the same restart with the CFL
/// of the SA equation reduced (IY-F551), and given up when that is killed as well. The stalled run is kept under the names of
/// [`COLD_FILES`] (a cold start) or [`STALLED_FILES`] (a warm start). When the re-solve is taken ([`recheck_verdict`]), it is the
/// case's result (IY-F535); otherwise the stalled result is given back its files and kept (IY-F536, with the note of the repeat if
/// there was one), the re-solve kept under the names of [`WARM_FILES`]. `zero_angle`: the scales of the agreement of an angle-0
/// case, `normal_read`: whether the table reads its normal force and moment ([`coefficients_agree`]). The agreement does not show
/// that the solution is independent of the start: the neighbour itself started from the stalled solution or from the cold one.
#[allow(clippy::too_many_arguments)]
fn recheck_stall(
    setup: &RunSetup,
    i: usize,
    stalled: CaseOutcome,
    nb: &CaseOutcome,
    zero_angle: Option<ZeroAngleScale>,
    normal_read: bool,
    hash: &str,
    tx: &mpsc::Sender<Event>,
) -> Result<CaseOutcome> {
    let spec = stalled.spec;
    let dir = spec.dir(&setup.work);
    let stalled_result = stalled.result.clone().expect("a stall has a result");
    let neighbour = nb.result.as_ref().expect("a converged neighbour has a result");
    // Read before the files of the stalled run are renamed.
    let cold = dir.join("history_startup.csv").exists();
    let head = recheck_head(&stalled_result, &dir, cold, &nb.spec.dir_name());
    let kept = stalled_files(cold);
    keep_stage_files(&dir, kept)?;
    crate::formulation::remove_restart(&dir.join("restart.dat"));
    let warm = WarmStart {
        restart: nb.spec.dir(&setup.work).join("restart.dat"),
        reference: neighbour.reference_peak,
        peaks: Reference::from_classification(&neighbour.convergence),
    };
    let mut notes = Vec::new();
    let again = run_rans_case_noted(setup, i, spec, hash, Some(warm), false, &mut notes, tx)?;
    let failed = again.error.as_deref().unwrap_or("no result");
    let verdict = recheck_verdict(setup, spec, &stalled_result, again.result.as_ref().ok_or(failed), cold, zero_angle, normal_read);
    let w = verdict_warning(&head, &verdict, cold);
    if verdict.is_ok() {
        let mut r = again.result.clone().expect("a taken re-solve has a result");
        warn_case(&spec, &w);
        r.warnings.push(w);
        write_done(&dir, &r)?;
        return Ok(CaseOutcome { result: Some(r), warm: true, ..again });
    }
    crate::formulation::remove_restart(&dir.join("restart.dat"));
    keep_stage_files(&dir, &WARM_FILES)?;
    restore_stage_files(&dir, kept)?;
    let mut r = stalled_result;
    // The notes of the re-solve (the repeat of IY-F551) belong to the result that is kept; a re-solve that ended with a result has
    // printed them with that result already.
    if again.result.is_none() {
        notes.iter().for_each(|n| warn_case(&spec, n));
    }
    r.warnings.extend(notes);
    warn_case(&spec, &w);
    r.warnings.push(w);
    write_done(&dir, &r)?;
    Ok(CaseOutcome { result: Some(r), ..stalled })
}

/// Codes of the notes of a run ([`run_rans_case_noted`]), which the stalled result keeps of a re-solve that is not taken.
const NOTE_CODES: [&str; 4] = ["[IY-F525]", "[IY-F527]", "[IY-F532]", "[IY-F551]"];

/// The re-check of a stall in an earlier run ([`recheck_stall`]) judged again with the options of this run, without a solve: the
/// stalled result and the re-solve, both kept in the case directory, are compared once more ([`recheck_verdict`]). When the verdict
/// changes, the files of the two runs change places and the result of the case changes with them; when only its text changes, the
/// new text is written. `None` when nothing changes, or when the result carries no verdict or the result of the other run is not
/// there (a re-solve that failed without a result: that verdict stands).
fn rejudge_recheck(setup: &RunSetup, o: &CaseOutcome, zero_angle: Option<ZeroAngleScale>, normal_read: bool) -> Result<Option<CaseOutcome>> {
    let Some(r) = o.result.as_ref() else { return Ok(None) };
    let Some(k) = r.warnings.iter().position(|w| w.starts_with("[IY-F535] ") || w.starts_with("[IY-F536] ")) else { return Ok(None) };
    let taken = r.warnings[k].starts_with("[IY-F535]");
    let Some((head, _)) = r.warnings[k]["[IY-F535] ".len()..].split_once(": ") else { return Ok(None) };
    let dir = o.spec.dir(&setup.work);
    let cold = dir.join(if taken { "history_startup_cold.csv" } else { "history_startup.csv" }).exists();
    let kept = stalled_files(cold);
    let read = |name: &str| std::fs::read_to_string(dir.join(name)).ok().and_then(|t| serde_json::from_str::<CaseResult>(&t).ok());
    let Some(other) = read(kept_done(if taken { kept } else { &WARM_FILES })) else { return Ok(None) };
    let (stalled, again) = if taken { (&other, r) } else { (r, &other) };
    let verdict = recheck_verdict(setup, o.spec, stalled, Ok(again), cold, zero_angle, normal_read);
    let w = verdict_warning(head, &verdict, cold);
    if verdict.is_ok() == taken {
        if w == r.warnings[k] {
            return Ok(None);
        }
        let mut same = r.clone();
        same.warnings[k] = w;
        write_done(&dir, &same)?;
        return Ok(Some(CaseOutcome { result: Some(same), ..o.clone() }));
    }
    warn_case(&o.spec, &w);
    // The notes of the re-solve, which a stalled result that is kept carries before its verdict ([`recheck_stall`]).
    let notes: Vec<String> = again.warnings.iter().filter(|w| NOTE_CODES.iter().any(|c| w.starts_with(c))).cloned().collect();
    crate::formulation::remove_restart(&dir.join("restart.dat"));
    let mut new = if taken {
        keep_stage_files(&dir, &WARM_FILES)?;
        restore_stage_files(&dir, kept)?;
        let mut s = stalled.clone();
        s.warnings.extend(notes);
        s
    } else {
        // The stalled result is kept with its files as its run left it: without the notes of the re-solve and the verdict.
        let mut own = r.clone();
        let from = if k >= notes.len() && own.warnings[k - notes.len()..k] == notes[..] { k - notes.len() } else { k };
        own.warnings.drain(from..=k);
        write_done(&dir, &own)?;
        keep_stage_files(&dir, kept)?;
        restore_stage_files(&dir, &WARM_FILES)?;
        again.clone()
    };
    new.warnings.push(w);
    write_done(&dir, &new)?;
    Ok(Some(CaseOutcome { result: Some(new), warm: !taken || !cold, ..o.clone() }))
}

#[derive(Clone, Copy, PartialEq)]
enum St {
    Pending,
    Running,
    Finished,
}

/// Runs the whole case matrix (see the module documentation). Returns the outcomes in case order;
/// failed cases are outcomes with `result = None`. Errors only on interruption or I/O problems.
pub fn run_all(setup: &RunSetup, progress: &(dyn Fn(CfdStage) + Sync)) -> Result<Vec<CaseOutcome>> {
    if !cfg!(unix) {
        bail!("[IY-F123] the CFD mode needs a Unix-like system (Linux, macOS or WSL)");
    }
    let cases = case_list(setup.opt);
    let n = cases.len();
    let _sig = SignalGuard::new();
    std::fs::create_dir_all(&setup.work)?;
    let hashes: Vec<String> = cases.iter().map(|c| case_hash(&hash_text(setup, c), &setup.mesh_for(c.mach).hash)).collect();
    // The hashes an earlier version may have recorded a result of the case under: of the text with the absolute paths (in this
    // work directory), and with the unrounded hash of its mesh ([`MeshRef::previous`]), of either text.
    let earlier: Vec<Vec<String>> = cases
        .iter()
        .map(|c| {
            let mesh = setup.mesh_for(c.mach);
            let (text, absolute) = (hash_text(setup, c), absolute_hash_text(setup, c));
            let mut h = vec![case_hash(&absolute, &mesh.hash)];
            if let Some(p) = &mesh.previous {
                h.extend([case_hash(&text, p), case_hash(&absolute, p)]);
            }
            h
        })
        .collect();
    let sources: Vec<Option<usize>> = (0..n).map(|i| warm_start_source_for(&cases, i, setup.opt.model != FlowModel::Rans)).collect();
    let mut outcomes: Vec<Option<CaseOutcome>> = vec![None; n];
    let mut state = vec![St::Pending; n];
    for i in 0..n {
        // Results stored before the six coefficients existed cannot feed a general table or the roll pair.
        let need6 = cases[i].is_roll() || setup.opt.general_table();
        let dir = cases[i].dir(&setup.work);
        // A result recorded under an earlier hash is recorded again under the hash of this run (without the work directory, so
        // that the table can be moved, and with the rounded hash of the mesh, so that it can be moved to another machine).
        let recorded = read_done(&dir, &hashes[i]).or_else(|| {
            let r = CaseResult { input_hash: hashes[i].clone(), ..earlier[i].iter().find_map(|h| read_done(&dir, h))? };
            let _ = write_done(&dir, &r);
            Some(r)
        });
        let finished = recorded.filter(|r| !need6 || r.coeffs6.is_some());
        // A result whose restart file is still there but cut (a stop that was cut short) is not reused: its warm successors would
        // read the cut file. The case is solved again.
        let restart = dir.join("restart.dat");
        let whole = finished.as_ref().is_none() || !restart.exists() || crate::outputs::restart_incomplete(&restart).is_none();
        if !whole {
            eprintln!("note: aero.cfd: case {}: its restart.dat is incomplete; the case is solved again", cases[i].dir_name());
        }
        if let Some(r) = finished.filter(|_| whole) {
            progress(CfdStage::CaseDone { index: i, total: n, mach: cases[i].mach, alpha: cases[i].alpha_deg, converged: r.converged });
            outcomes[i] = Some(CaseOutcome { spec: cases[i], result: Some(r), error: None, cached: true, warm: false, assessment: Classification::default() });
            state[i] = St::Finished;
        }
    }
    let rans = setup.opt.model == FlowModel::Rans;
    // RANS: a stall of an earlier run that this run solves again ([`stall_to_recheck`]) is checked as well. Its converged neighbour
    // has to start the re-solve; when that neighbour's restart file is gone, both are solved again in this run (the neighbour warm
    // from the new solution of the stalled case).
    let recheck = |o: &CaseOutcome, c: usize| stall_to_recheck(o, &cases[c].dir(&setup.work), setup.opt.recheck_stalls);
    if rans {
        for c in 0..n {
            if !outcomes[c].as_ref().is_some_and(|o| recheck(o, c)) {
                continue;
            }
            if let Some(nb) = converged_neighbour(&cases, &outcomes, c).filter(|&nb| !cases[nb].dir(&setup.work).join("restart.dat").exists()) {
                let what = if outcomes[c].as_ref().is_some_and(|o| cold_stall(o, &cases[c].dir(&setup.work))) {
                    "its cold start stalled short of the peak of its startup"
                } else {
                    "it stalled"
                };
                for j in [c, nb] {
                    outcomes[j] = None;
                    state[j] = St::Pending;
                }
                eprintln!(
                    "note: aero.cfd: case {}: {what} and was not checked from a converged neighbour; it is solved again with {} to check it",
                    cases[c].dir_name(),
                    cases[nb].dir_name()
                );
            }
        }
    }
    // A restart file goes once every case that starts from it has finished; with `hold`, a converged RANS case of a Mach number
    // with a stall that this run solves again ([`stall_to_recheck`]) keeps it for the re-solve that starts from it.
    let cleanup = |state: &[St], outcomes: &[Option<CaseOutcome>], hold: bool| {
        let stalled = |m: f64| (0..n).any(|c| state[c] == St::Finished && cases[c].mach == m && outcomes[c].as_ref().is_some_and(|o| recheck(o, c)));
        for s in 0..n {
            let converged = outcomes[s].as_ref().and_then(|o| o.result.as_ref()).is_some_and(|r| r.converged);
            if hold && rans && converged && stalled(cases[s].mach) {
                continue;
            }
            if state[s] == St::Finished && (0..n).filter(|&j| sources[j] == Some(s)).all(|j| state[j] == St::Finished) {
                crate::formulation::remove_restart(&cases[s].dir(&setup.work).join("restart.dat"));
            }
        }
    };
    cleanup(&state, &outcomes, true);
    let mut error: Option<anyhow::Error> = None;
    std::thread::scope(|sc| {
        let (tx, rx) = mpsc::channel::<Event>();
        let mut running = 0usize;
        loop {
            if error.is_none() && !CANCEL.load(Ordering::SeqCst) {
                while running < setup.parallel.max(1) {
                    let Some(i) = (0..n).find(|&i| state[i] == St::Pending && sources[i].is_none_or(|s| state[s] == St::Finished)) else { break };
                    state[i] = St::Running;
                    running += 1;
                    // A restart file is only read on the mesh it was written on (RANS: every Mach number has its own mesh and
                    // its chains stay within the Mach number, so this never drops one; Euler shares one mesh).
                    let restart = sources[i]
                        .filter(|&s| setup.mesh_for(cases[s].mach).hash == setup.mesh_for(cases[i].mach).hash)
                        .and_then(|s| {
                            outcomes[s].as_ref().and_then(|o| o.result.as_ref()).map(|r| (s, r.reference_peak, Reference::from_classification(&r.convergence)))
                        })
                        .map(|(s, reference, peaks)| WarmStart { restart: cases[s].dir(&setup.work).join("restart.dat"), reference, peaks })
                        .filter(|w| w.restart.exists());
                    progress(CfdStage::Case { index: i, total: n, mach: cases[i].mach, alpha: cases[i].alpha_deg, iter: 0, residual: 0.0 });
                    let tx = tx.clone();
                    let (spec, hash) = (cases[i], hashes[i].clone());
                    sc.spawn(move || {
                        let r = run_case(setup, i, spec, &hash, restart, &tx);
                        let mut outcome = r.unwrap_or_else(|e| CaseOutcome {
                            spec,
                            result: None,
                            error: Some(e.to_string()),
                            cached: false,
                            warm: false,
                            assessment: Classification::default(),
                        });
                        if outcome.result.is_none() {
                            if outcome.assessment.is_blank() {
                                outcome.assessment = assess_failed(setup, &spec);
                            }
                            // The record of the failure (not of an interruption): why, and how the history it left classifies.
                            if !CANCEL.load(Ordering::SeqCst) {
                                let record = FailedRecord {
                                    input_hash: hash.clone(),
                                    mach: spec.mach,
                                    alpha_deg: spec.alpha_deg,
                                    beta_deg: spec.beta_deg,
                                    roll_hat: spec.roll_hat,
                                    error: outcome.error.clone().unwrap_or_default(),
                                    convergence: outcome.assessment.clone(),
                                };
                                if let Err(e) = write_failed(&spec.dir(&setup.work), &record) {
                                    eprintln!(
                                        "{}",
                                        crate::coded_line(
                                            "warning",
                                            &format!("aero.cfd: case {}:", spec.dir_name()),
                                            &format!("cannot record the failure: {e:#}")
                                        )
                                    );
                                }
                            }
                        }
                        let _ = tx.send(Event::Finished { i, outcome: Box::new(outcome) });
                    });
                }
            }
            if running == 0 {
                break;
            }
            match rx.recv_timeout(Duration::from_millis(300)) {
                Ok(Event::Progress { i, iter, residual }) => {
                    progress(CfdStage::Case { index: i, total: n, mach: cases[i].mach, alpha: cases[i].alpha_deg, iter, residual })
                }
                Ok(Event::Finished { i, outcome }) => {
                    running -= 1;
                    state[i] = St::Finished;
                    if CANCEL.load(Ordering::SeqCst) {
                        error = Some(anyhow!("[IY-F111] interrupted"));
                    } else {
                        let conv = outcome.result.as_ref().is_some_and(|r| r.converged);
                        progress(CfdStage::CaseDone { index: i, total: n, mach: cases[i].mach, alpha: cases[i].alpha_deg, converged: conv });
                    }
                    outcomes[i] = Some(*outcome);
                    cleanup(&state, &outcomes, true);
                }
                Err(_) => {}
            }
        }
    });
    if let Some(e) = error {
        return Err(e);
    }
    if CANCEL.load(Ordering::SeqCst) {
        bail!("[IY-F111] interrupted");
    }
    // RANS: the re-check of a stall of an earlier run is judged again with the options of this run ([`rejudge_recheck`]); then every
    // stall that `recheck_stalls` names is solved again from its converged neighbour ([`recheck_stall`]). The cases of one Mach number
    // are checked in the order of the case list (a checked case can be the converged neighbour of the next one); the Mach numbers,
    // whose cases never start from one another, side by side, as many at a time as cases run in parallel.
    let zero_scale = |local: &[Option<CaseOutcome>], c: usize| {
        offset_partner(setup.opt, &cases, c)
            .and_then(|p| local[p].as_ref())
            .and_then(|p| p.result.as_ref())
            .map(|r| ZeroAngleScale { force: r.coeffs.ca.abs().max(r.coeffs.cn.abs()), cn: r.coeffs.cn.abs() })
    };
    if rans {
        for c in 0..n {
            let Some(o) = outcomes[c].as_ref() else { continue };
            if let Some(judged) = rejudge_recheck(setup, o, zero_scale(&outcomes, c), normal_read(setup.opt, &cases, &outcomes, c))? {
                outcomes[c] = Some(judged);
            }
        }
        let is_stall = |o: &Option<CaseOutcome>, c: usize| o.as_ref().is_some_and(|o| recheck(o, c));
        let mut machs: Vec<f64> = Vec::new();
        for c in 0..n {
            if is_stall(&outcomes[c], c) && !machs.contains(&cases[c].mach) {
                machs.push(cases[c].mach);
            }
        }
        let next = std::sync::atomic::AtomicUsize::new(0);
        let before = &outcomes;
        let checked: Vec<Result<Vec<(usize, CaseOutcome)>>> = std::thread::scope(|sc| {
            let workers: Vec<_> = (0..setup.parallel.max(1).min(machs.len()))
                .map(|_| {
                    sc.spawn(|| -> Result<Vec<(usize, CaseOutcome)>> {
                        let mut out = Vec::new();
                        while let Some(&m) = machs.get(next.fetch_add(1, Ordering::SeqCst)) {
                            let mut local = before.clone();
                            for c in (0..n).filter(|&c| cases[c].mach == m) {
                                if !is_stall(&local[c], c) {
                                    continue;
                                }
                                let restart = |nb: &usize| cases[*nb].dir(&setup.work).join("restart.dat").exists();
                                let Some(nb) = converged_neighbour(&cases, &local, c).filter(restart) else { continue };
                                progress(CfdStage::Case { index: c, total: n, mach: cases[c].mach, alpha: cases[c].alpha_deg, iter: 0, residual: 0.0 });
                                let (zero, read) = (zero_scale(&local, c), normal_read(setup.opt, &cases, &local, c));
                                let stalled = local[c].take().expect("a stall has an outcome");
                                let (tx, _rx) = mpsc::channel::<Event>();
                                let nb = local[nb].as_ref().expect("a converged neighbour");
                                let o = recheck_stall(setup, c, stalled, nb, zero, read, &hashes[c], &tx)?;
                                if CANCEL.load(Ordering::SeqCst) {
                                    bail!("[IY-F111] interrupted");
                                }
                                let conv = o.result.as_ref().is_some_and(|r| r.converged);
                                progress(CfdStage::CaseDone { index: c, total: n, mach: cases[c].mach, alpha: cases[c].alpha_deg, converged: conv });
                                local[c] = Some(o.clone());
                                out.push((c, o));
                            }
                        }
                        Ok(out)
                    })
                })
                .collect();
            workers.into_iter().map(|w| w.join().expect("a re-check worker panicked")).collect()
        });
        for r in checked {
            for (c, o) in r? {
                outcomes[c] = Some(o);
            }
        }
        cleanup(&state, &outcomes, false);
    } else {
        judge_on_table_scales(setup, &cases, &mut outcomes);
    }
    let outcomes: Vec<CaseOutcome> = outcomes.into_iter().map(|o| o.expect("every case has an outcome")).collect();
    for line in failure_summary(&outcomes) {
        eprintln!("{line}");
    }
    Ok(outcomes)
}

/// The case at the smallest positive angle of attack of the Mach number of the angle-0 case `c` (sideslip 0, no roll), on whose
/// scales the normal force and moment of `c` are judged (`alpha_mode` mirror or offset): `None` for another case, in `single`
/// mode, or without such a case. In `offset` mode the table subtracts the normal force and moment of `c` from every positive
/// angle; in `mirror` mode it takes the odd part of each +-alpha pair and subtracts them only at an angle whose pair lacks a side
/// ([`crate::table::apply_alpha_mode`]).
fn offset_partner(opt: &CfdOptions, cases: &[CaseSpec], c: usize) -> Option<usize> {
    let a = cases[c];
    if opt.alpha_mode == AlphaMode::Single || a.alpha_deg != 0.0 || a.beta_deg != 0.0 || a.is_roll() {
        return None;
    }
    (0..cases.len())
        .filter(|&j| cases[j].mach == a.mach && cases[j].alpha_deg > 0.0 && cases[j].beta_deg == 0.0 && !cases[j].is_roll())
        .min_by(|&x, &y| cases[x].alpha_deg.total_cmp(&cases[y].alpha_deg))
}

/// The rows of `h` the case with the result `r` was judged on.
fn judged_rows(r: &CaseResult, h: &History) -> usize {
    match r.convergence.rows_judged {
        0 => h.rows.len(),
        n => n.min(h.rows.len()),
    }
}

/// The scales of an Euler angle-0 offset case from the history of its partner ([`offset_partner`]): the mean forces over the last
/// `stable_window` rows the partner was judged on.
fn zero_angle_from_history(setup: &RunSetup, partner: &CaseOutcome) -> Option<ZeroAngleScale> {
    let r = partner.result.as_ref()?;
    let h = History::read(&partner.spec.dir(&setup.work).join("history.csv")).ok()?;
    let n = judged_rows(r, &h);
    let w = setup.opt.stable_window.min(n);
    if w == 0 {
        return None;
    }
    let mean = |names: &[&str]| h.col(names).map(|k| h.rows[n - w..n].iter().map(|row| row[k]).sum::<f64>() / w as f64);
    let (fx, fz) = (mean(&["CFx", "CD"])?, mean(&["CFz", "CL"])?);
    Some(ZeroAngleScale { force: fx.abs().max(fz.abs()), cn: fz.abs() })
}

/// Euler: classifies every finished case again at the row it was judged at, on the scales its coefficients enter the table with:
/// the axial force against the larger of the force scale and the axial coefficient the table holds at the node
/// ([`RunSetup::table_axial`]), and the normal force and moment of an angle-0 offset case on the case at the smallest positive
/// angle ([`offset_partner`]). That classification is the case's: the status the table, the counts and the exit status take, for
/// a case taken from an earlier run too (the scales are not part of the SU2 input). The run, its coefficients and `done.json` keep
/// the classification on the case's own scales; a case whose status changes carries IY-F537.
fn judge_on_table_scales(setup: &RunSetup, cases: &[CaseSpec], outcomes: &mut [Option<CaseOutcome>]) {
    let zero: Vec<Option<ZeroAngleScale>> = (0..cases.len())
        .map(|c| offset_partner(setup.opt, cases, c).and_then(|p| outcomes[p].as_ref()).and_then(|p| zero_angle_from_history(setup, p)))
        .collect();
    for (o, zero_angle) in outcomes.iter_mut().zip(zero) {
        let Some(o) = o.as_mut() else { continue };
        let spec = o.spec;
        let Some(r) = o.result.as_mut().filter(|_| !spec.is_roll()) else { continue };
        // The total angle of attack, as the table builders take the axial terms.
        let total = (spec.alpha_deg.to_radians().cos() * spec.beta_deg.to_radians().cos()).clamp(-1.0, 1.0).acos();
        let table_axial = setup.table_axial.map(|f| f(spec.mach, total.min(std::f64::consts::PI - total)));
        if table_axial.is_none() && zero_angle.is_none() {
            continue;
        }
        let Ok(h) = History::read(&spec.dir(&setup.work).join("history.csv")) else { continue };
        if h.rows.is_empty() {
            continue;
        }
        let own = assessed_run(setup, &spec, length_ratio(setup, spec.mach), Reference::from_classification(&r.convergence), false);
        let class = classify(&h, judged_rows(r, &h), &Run { table_axial, zero_angle, ..own }, &Criteria::default());
        if class.status != r.convergence.status {
            let w = format!(
                "[IY-F537] classified {} on the scales its coefficients enter the table with ({}); on its own scales the run was classified {} ({})",
                class.status.name(),
                class.reason,
                r.convergence.status.name(),
                r.convergence.reason
            );
            eprintln!("{}", crate::coded_line("warning", &format!("aero.cfd: case {}:", spec.dir_name()), &w));
            r.warnings.push(w);
        }
        r.convergence = class;
    }
}

/// One line per failed case with its reason (first line of the error), printed at the end of a run.
pub fn failure_summary(outcomes: &[CaseOutcome]) -> Vec<String> {
    outcomes
        .iter()
        .filter(|o| o.result.is_none())
        .map(|o| {
            let why = o.error.as_deref().unwrap_or("unknown reason").lines().next().unwrap_or("");
            crate::coded_line("error", &format!("aero.cfd: case {} failed:", o.spec.dir_name()), why)
        })
        .collect()
}

/// `status` column of `cfd_cases.csv` of a case with the result `r` (`None`: failed): `converged`, `unconverged` (accepted as a
/// limit cycle or with a stalled residual), `accepted` (kept without converging) or `failed`.
pub(crate) fn csv_status(r: Option<&CaseResult>) -> &'static str {
    match r {
        Some(r) if r.converged => "converged",
        Some(r) if r.limit_cycle => "unconverged",
        Some(_) => "accepted",
        None => "failed",
    }
}

/// `rans_verdict` column of `cfd_cases.csv`: `converged`, `limit_cycle` or `stalled` for a RANS result; `not_converged` for a
/// case that ended without meeting the acceptance rule and was kept (see [`limit_outcome`]); empty otherwise.
pub(crate) fn rans_verdict_name(r: Option<&CaseResult>) -> &'static str {
    match r {
        Some(r) if r.reference_peak.is_none() => "",
        Some(r) if r.stalled => "stalled",
        Some(r) if r.limit_cycle => "limit_cycle",
        Some(r) if !r.converged => "not_converged",
        Some(_) => "converged",
        None => "",
    }
}

/// Writes `cfd_cases.csv`: every solved case (raw, including the negative angles of `mirror` mode)
/// with its convergence information, followed in `mirror` mode by the combined odd/even rows
/// (`status = combined`, `corrected` are the points of [`crate::table::apply_alpha_mode`]).
/// `cn`, `nose_moment`, `xcp_m` are the values the table uses: offset-corrected in `offset` mode,
/// equal to the raw ones in `single` mode, empty on raw `mirror` rows. `residual_first` / `residual_last` are the
/// first density residual and the one at the judged row (the stop decision, else the last row) of the (RANS: second-order) history; RANS rows add the reference peak of the
/// acceptance (`residual_reference`), the drop below it the verdict rests on (`residual_drop`) and the verdict
/// (`rans_verdict`: `converged`, `limit_cycle`, `stalled`, `not_converged`), which are empty for Euler. The last four columns are the
/// classification of [`crate::convergence`]: the status (`convergence`: `converged`, `unfinished`, `stalled`,
/// `limit_cycle`, `diverged`, `unknown`; also for failed cases, from the history they left), the equation furthest
/// from what it needs (`worst_equation`) with the orders it dropped (`worst_equation_drop`), and the largest relative
/// half-range of the judged coefficients over the last window (`coefficient_half_range_max`); empty on `combined` rows.
pub fn write_cases_csv(path: &Path, outcomes: &[CaseOutcome], corrected: &[SolvedPoint], mode: AlphaMode) -> Result<()> {
    use std::fmt::Write;
    let mut s = String::from(
        "mach,alpha_deg,status,iterations,residual_first,residual_last,cn_raw,ca_cfd,nose_moment_raw,xcp_raw_m,cn,nose_moment,xcp_m,wall_seconds,warm_start,beta_deg,roll_hat,cx,cy,cz,cl,cm,cn_yaw,\
         residual_reference,residual_drop,rans_verdict,convergence,worst_equation,worst_equation_drop,coefficient_half_range_max\n",
    );
    let f = |v: Option<f64>| v.map_or(String::new(), |x| format!("{x:.8e}"));
    let corr = |o: &CaseOutcome| {
        if o.spec.beta_deg != 0.0 || o.spec.is_roll() {
            return None;
        }
        corrected.iter().find(|p| p.mach == o.spec.mach && p.alpha_deg == o.spec.alpha_deg).and_then(|p| p.coeffs)
    };
    let used = |c: &BodyCoeffs| (Some(c.cn), Some(c.mom), c.xcp());
    for o in outcomes {
        let status = csv_status(o.result.as_ref());
        let r = o.result.as_ref();
        let c6 = r.and_then(|r| r.coeffs6);
        let (cn, mom, xcp) = if mode == AlphaMode::Mirror { (None, None, None) } else { corr(o).as_ref().map_or((None, None, None), used) };
        let conv = o.convergence();
        let worst = conv.worst_equation();
        let _ = writeln!(
            s,
            "{},{},{},{},{},{},{},{},{},{},{},{},{},{:.1},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}",
            o.spec.mach,
            o.spec.alpha_deg,
            status,
            r.map_or(0, |r| r.iterations),
            f(r.and_then(|r| r.residual_first)),
            f(r.and_then(|r| r.residual_last)),
            f(r.map(|r| r.coeffs.cn)),
            f(r.map(|r| r.coeffs.ca)),
            f(r.map(|r| r.coeffs.mom)),
            f(r.and_then(|r| r.coeffs.xcp())),
            f(cn),
            f(mom),
            f(xcp),
            r.map_or(0.0, |r| r.wall_seconds),
            o.warm,
            o.spec.beta_deg,
            o.spec.roll_hat,
            f(c6.map(|c| c.cx)),
            f(c6.map(|c| c.cy)),
            f(c6.map(|c| c.cz)),
            f(c6.map(|c| c.cl)),
            f(c6.map(|c| c.cm)),
            f(c6.map(|c| c.cn)),
            f(r.and_then(|r| r.reference_peak).map(|p| p.rho)),
            f(r.and_then(|r| r.residual_drop)),
            rans_verdict_name(r),
            conv.status.name(),
            worst.map_or("", |e| e.name.as_str()),
            f(worst.and_then(|e| e.drop)),
            f(conv.max_half_range())
        );
    }
    if mode == AlphaMode::Mirror {
        for p in corrected.iter().filter(|p| p.alpha_deg > 0.0) {
            let (cn, mom, xcp) = p.coeffs.as_ref().map_or((None, None, None), used);
            let _ = writeln!(s, "{},{},combined,,,,,{},,,{},{},{},,,,,,,,,,,,,,,,,", p.mach, p.alpha_deg, f(p.coeffs.map(|c| c.ca)), f(cn), f(mom), f(xcp));
        }
    }
    std::fs::write(path, s).with_context(|| format!("cannot write {}", path.display()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::{Limiter, Scheme};
    use crate::test_tmp::TempDir;
    use crate::tools::ToolInfo;
    use aero::atmosphere::AtmosphereModel;
    use std::os::unix::fs::PermissionsExt;

    #[test]
    fn multigrid_levels_are_read_from_the_su2_log() {
        let none = "Setting the multigrid structure.\nFinding max control volume width.\n";
        assert_eq!(multigrid_levels_built(none), 0);
        let two = "Setting the multigrid structure.\n+----+\n|  MG Level|       CVs|Aggl. Rate|       CFL|\n+----+\n|         0|     29545|    1/1.00|         5|\n|         1|     11308|    1/2.61|   5.44538|\n+----+\nFinding max control volume width.\n";
        assert_eq!(multigrid_levels_built(two), 2);
    }

    /// Shell functions of both mock solvers: the output files as SU2 8.3 writes them, valid ones (the runner checks them), and
    /// written in two halves with a pause between, so that a writer that is killed in the middle leaves a cut file.
    /// `write_files NVAR PAUSE YPLUS ITERATION`: the restart (a binary SU2 restart of two points and NVAR variables: Density
    /// and, with 2, Nu_Tilde), `surface_flow.csv` and `surface_flow.vtk` (three points, one triangle, Density, and a Y_Plus
    /// section with YPLUS when given), in the order SU2 writes them; `restart.iter` and the title of the VTK name the iteration.
    const MOCK_FILES: &str = r#"
nul() { n=$1; while [ $n -gt 0 ]; do printf '\000'; n=$((n-1)); done; }
restart_head() {
  printf '\354\053\010\000'
  if [ "$1" = 2 ]; then printf '\002\000\000\000'; else printf '\001\000\000\000'; fi
  printf '\002\000\000\000\000\000\000\000\000\000\000\000'
  printf Density; nul 26
  [ "$1" = 2 ] && { printf Nu_Tilde; nul 25; }
}
write_files() {
  rf=${rf:-restart.dat}
  restart_head $1 > $rf; sleep $2; nul $(( $1 * 16 )) >> $rf; echo $4 > restart.iter
  printf '"PointID","x","Density"\n0, 0, 1\n1, 0.5, 1\n2, 1, 1\n' > surface_flow.csv
  printf '# vtk DataFile Version 3.0\nvtk output %s\nASCII\nDATASET UNSTRUCTURED_GRID\nPOINTS 3 double\n0\t0\t0\t5e-1\t0\t0\t1\t0\t0\t\nCELLS 1\t4\n3\t0\t1\t2\t\nCELL_TYPES 1\n5\t\nPOINT_DATA 3\n\nSCALARS Density double 1\nLOOKUP_TABLE default\n' $4 > surface_flow.vtk
  sleep $2
  printf '1\t1\t1\t' >> surface_flow.vtk
  [ -n "$3" ] && printf '\nSCALARS Y_Plus double 1\nLOOKUP_TABLE default\n%s\t%s\t0.1\t' $3 $3 >> surface_flow.vtk
  case "$mode" in cutrestart) head -c 40 $rf > cut.part; mv cut.part $rf;; cutvtk) head -c 150 surface_flow.vtk > cut.part; mv cut.part surface_flow.vtk;; cutcsv) head -c 30 surface_flow.csv > cut.part; mv cut.part surface_flow.csv;; lostcsv) rm -f surface_flow.csv;; esac
}
"#;

    fn mock(script: &str) -> String {
        script.replacen("#FILES#", MOCK_FILES, 1)
    }

    /// Mock SU2: parses MACH_NUMBER / AOA / RESTART_SOL from case.cfg, writes a fake history.csv.
    /// MODE (first line of `mode` file next to the script): ok | fail | stall | slow | ewarm (100 rows: a cold start falls from
    /// -1 to -10.9, a warm start from -4 to -6.5) | nan | trend | trendlimit | writeslow (as slow, and the final write after a
    /// SIGTERM takes 2 s) | cutrestart | cutvtk | cutcsv (a file of the end of the run is cut) | ehigh (as ok, and a warm start's
    /// residual stays at 0.5, 1.5 orders above the peak of the cold start) | stubborn (as slow, ignores SIGTERM and never ends by
    /// itself; its pid goes to `rank.pid`) | chatter (the density falls by 0.05 orders per row to -5 and then chatters
    /// between -4.7 and -5.3 with CFx between 0.297 and 0.303, in blocks of 10 rows) | plateau (the density falls by 0.05 orders
    /// per row to -3 and stays there, CFx 0.3). Each run of these two modes writes a line to `stages_e` (`first`, or `limiter`
    /// when its file sets `LIMITER_ITER`) | a0swing (300 rows, the density falls 0.25 orders per row to -9; at alpha 0 CFx 0.02,
    /// CFz 0 and CMy 0 swing by 4e-4, 2e-4 and 3e-3 with a period of 20 rows, at alpha 4 CFx 0.03, CFz 0.7, CMy -7).
    ///
    /// The live modes (slow, trend, trendlimit, writeslow) behave like SU2 8.3: the history grows row by row, the files of an
    /// iteration are written after its history row when the iteration is a positive multiple of OUTPUT_WRT_FREQ, and a SIGTERM
    /// only sets a flag: the next iteration ends the run after writing every file anew.
    const MOCK: &str = r#"#!/bin/sh
cfg=$1
mach=$(grep '^MACH_NUMBER' $cfg | cut -d' ' -f2)
aoa=$(grep '^AOA' $cfg | cut -d' ' -f2)
restart=$(grep '^RESTART_SOL' $cfg | cut -d' ' -f2)
mode=$(cat "$(dirname "$0")/mode")
echo "$mach $aoa $restart" >> "$(dirname "$0")/calls"
echo "mock su2 $mode"
[ "$mode" = fail ] && { echo "boom" >&2; exit 1; }
#FILES#
case "$mode" in slow|trend|trendlimit|writeslow|lostcsv|badexit|stubborn|chatter|plateau) live=1;; *) live=0;; esac
if [ $live = 1 ]; then
  stop=0; trap 'stop=1' TERM
  # stubborn: ignores SIGTERM and never exits by itself (a rank that the launcher cannot take down); its pid is written down
  [ "$mode" = stubborn ] && { trap '' TERM; echo $$ > "$(dirname "$0")/rank.pid"; }
  pause=0; [ "$mode" = writeslow ] && pause=1
  ec=0; [ "$mode" = badexit ] && ec=3
  sol=$(grep '^SOLUTION_FILENAME' $cfg | cut -d' ' -f2)
  [ -n "$sol" ] && { [ -f "$sol" ] && echo "$mach $aoa $sol $(cat $(dirname $sol)/restart.iter)" || echo "$mach $aoa $sol missing"; } >> "$(dirname "$0")/solutions"
  freq=$(grep '^OUTPUT_WRT_FREQ' $cfg | cut -d' ' -f2)
  stage=first; grep -q '^LIMITER_ITER' $cfg && stage=limiter
  case "$mode" in chatter|plateau) echo "$mach $aoa $stage" >> "$(dirname "$0")/stages_e";; esac
  echo '"Inner_Iter","rms[Rho]","CFx","CFz","CMy"' > history.csv
  # Rows are written by shell builtins only: a child killed inside a row (e.g. bc) would leave an empty field, which SU2 never
  # writes.
  fz=$(echo "$aoa * 0.05" | bc -l); my=$(echo "0 - $aoa * 0.08" | bc -l)
  iters=$(grep '^ITER' $cfg | cut -d' ' -f2); [ $iters -gt 1000 ] && iters=1000
  i=0
  while [ $i -lt $iters ]; do
    if [ "$mode" = slow ] || [ "$mode" = lostcsv ] || [ "$mode" = badexit ] || [ "$mode" = stubborn ]; then
      r=$((100 + 2 * i))
      printf '%d,-%d.%02d,0.3,%s,%s\n' $i $((r / 100)) $((r % 100)) $fz $my >> history.csv
    elif [ "$mode" = chatter ] || [ "$mode" = plateau ]; then
      b=$(( (i / 10) % 2 )); c=300000
      if [ "$mode" = plateau ]; then
        r=$((100 + 5 * i)); [ $r -gt 300 ] && r=300
      else
        r=$((100 + 5 * i)); [ $r -ge 500 ] && { r=$((470 + 60 * b)); c=$((297000 + 6000 * b)); }
      fi
      printf '%d,-%d.%02d,0.%06d,%s,%s\n' $i $((r / 100)) $((r % 100)) $c $fz $my >> history.csv
    else
      # residual 1e-6 at row 200; CFz (1e-9 units) still falling by 3e-5 per row until row 300 (trendlimit: until 600)
      r=$((100 + 5 * i / 2))
      flat=300; [ "$mode" = trendlimit ] && flat=600
      d=$((flat - i)); [ $d -lt 0 ] && d=0
      c=$((200000000 + 30000 * d))
      printf '%d,-%d.%02d,0.3,%d.%09d,-0.32\n' $i $((r / 100)) $((r % 100)) $((c / 1000000000)) $((c % 1000000000)) >> history.csv
    fi
    [ $i -gt 0 ] && [ $(( i % freq )) -eq 0 ] && write_files 1 0 "" $i
    [ $stop = 1 ] && { write_files 1 $pause "" $i; exit $ec; }
    sleep 0.005
    i=$((i+1))
  done
  write_files 1 0 "" $((i - 1))
  [ "$mode" = stubborn ] && while :; do sleep 0.2; done
  exit 0
fi
if [ "$mode" = eflip ]; then
  # converged rows at once (the runner decides to stop), then rows that would fail the acceptance on their own: SU2 goes on
  # until it is sent SIGTERM (6 s at most), writes the rows of the iterations it still runs, and ends
  stop=0; trap 'stop=1' TERM
  echo '"Inner_Iter","rms[Rho]","CFx","CFz","CMy"' > history.part
  i=0
  while [ $i -lt 80 ]; do echo "$i,-$((10 + i / 10)).$((i % 10)),0.3,0.2,-0.32" >> history.part; i=$((i+1)); done
  mv history.part history.csv
  t=0; while [ $stop = 0 ] && [ $t -lt 60 ]; do sleep 0.1; t=$((t+1)); done
  while [ $i -lt 100 ]; do echo "$i,-3.0,0.3,0.$((2 + 3 * (i % 2))),-0.32" >> history.csv; i=$((i+1)); done
  write_files 1 0 "" 99
  exit 0
fi
n=100; case $mode in stall|unstable) n=30;; a0swing) n=300;; esac
# ok: the density falls 0.25 orders per row to a floor of -9 (reached at row 32), the coefficients are constant: converged
# at the end of the 100 iterations. stall / unstable: 30 rows, the density still falling (0.02 / 0.2 orders per row), unstable
# with a force that alternates. nan: as ok, but a density that is not a number in the fifth row from the end.
awk -v mode="$mode" -v aoa="$aoa" -v restart="$restart" -v n="$n" 'BEGIN {
  print "\"Inner_Iter\",\"rms[Rho]\",\"CFx\",\"CFz\",\"CMy\""
  for (i = 0; i < n; i++) {
    if (mode == "stall") r = -1.0 - 0.02 * i
    else if (mode == "unstable") r = -1.0 - 0.2 * i
    else if (mode == "ewarm") r = (restart == "YES") ? -4.0 - 0.025 * i : -1.0 - 0.1 * i
    else if (mode == "ehigh" && restart == "YES") r = 0.5
    else { r = -1.0 - 0.25 * i; if (r < -9) r = -9 }
    fx = 0.3; fz = aoa * 0.05; my = 0 - aoa * 0.08
    if (mode == "unstable") fz = aoa * 0.05 + (i % 2) * 0.3
    if (mode == "a0swing") {
      s = sin(6.283185307179586 * i / 20)
      if (aoa == 0) { fx = 0.02 + 0.0004 * s; fz = 0.0002 * s; my = 0.003 * s } else { fx = 0.03; fz = aoa * 0.175; my = 0 - aoa * 1.75 }
    }
    rs = (mode == "nan" && i == n - 5) ? "nan" : sprintf("%.12g", r)
    printf "%d,%s,%.12g,%.12g,%.12g\n", i, rs, fx, fz, my
  }
}' > history.part
write_files 1 0 "" $((n - 1))
# published at once, so that the early-stop poll never judges a part of it
mv history.part history.csv
exit 0
"#;

    fn tools_with(script: &Path) -> ToolReport {
        let ok = |p: Option<PathBuf>| ToolInfo { name: "x", path: p, version: Some("mock".into()), problem: None };
        ToolReport { prefix: None, su2: ok(Some(script.to_path_buf())), mpi: ok(None), gmsh: ok(None), manifold: ok(None) }
    }

    struct Env {
        dir: TempDir,
        tools: ToolReport,
        opt: CfdOptions,
    }

    fn env(name: &str, mode: &str) -> Env {
        let dir = TempDir::new(&format!("runner_{name}"));
        std::fs::create_dir_all(&dir).unwrap();
        let script = dir.join("su2_mock.sh");
        std::fs::write(&script, mock(MOCK)).unwrap();
        std::fs::set_permissions(&script, std::fs::Permissions::from_mode(0o755)).unwrap();
        std::fs::write(dir.join("mode"), mode).unwrap();
        std::fs::write(dir.join("mesh.su2"), "x").unwrap();
        let opt = CfdOptions {
            machs: vec![0.5, 2.0],
            alphas_deg: vec![0.0, 4.0, 8.0],
            alpha_mode: AlphaMode::Single,
            ranks_per_case: 1,
            parallel_cases: 2,
            iterations: 100,
            ..Default::default()
        };
        Env { tools: tools_with(&script), dir, opt }
    }

    impl Env {
        fn setup(&self) -> RunSetup<'_> {
            RunSetup {
                opt: &self.opt,
                dims: RefDims { length: 0.1, area: 0.0078 },
                atm: AtmosphereModel::default().at(0.0),
                meshes: vec![MeshRef { mach: None, hash: "mh".into(), file: self.dir.join("mesh.su2"), previous: None }],
                work: self.dir.join("work"),
                ranks: self.opt.ranks_per_case,
                parallel: self.opt.parallel_cases,
                tools: &self.tools,
                table_axial: None,
            }
        }
        fn calls(&self) -> Vec<String> {
            std::fs::read_to_string(self.dir.join("calls")).unwrap_or_default().lines().map(str::to_string).collect()
        }
    }

    // The runner tests share the process-wide cancel flag; run them one at a time.
    static SERIAL: std::sync::Mutex<()> = std::sync::Mutex::new(());

    /// The setup of `e` with its work directory at `work` and the mesh inside it (`work/mesh/mesh.su2`, where the CFD mode makes it).
    fn setup_in<'a>(e: &'a Env, work: &Path) -> RunSetup<'a> {
        let file = work.join("mesh/mesh.su2");
        std::fs::create_dir_all(file.parent().unwrap()).unwrap();
        if !file.exists() {
            std::fs::write(&file, "x").unwrap();
        }
        RunSetup { meshes: vec![MeshRef { mach: None, hash: "mh".into(), file, previous: None }], work: work.to_path_buf(), ..e.setup() }
    }

    #[test]
    fn a_table_moved_to_another_work_directory_reuses_its_cases() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env("moved", "ok");
        let a = e.dir.join("first/work");
        assert!(run_all(&setup_in(&e, &a), &|_| {}).unwrap().iter().all(|o| o.result.is_some()));
        let n0 = e.calls().len();
        // The whole work directory, the mesh with it, copied to another place.
        let b = e.dir.join("second/work");
        std::fs::create_dir_all(b.parent().unwrap()).unwrap();
        assert!(std::process::Command::new("cp").arg("-a").arg(&a).arg(&b).status().unwrap().success());
        let again = run_all(&setup_in(&e, &b), &|_| {}).unwrap();
        assert_eq!(e.calls().len(), n0, "no case is solved again: {:?}", e.calls());
        assert!(again.iter().all(|o| o.cached && o.result.is_some()));
    }

    #[test]
    fn an_euler_case_is_judged_again_on_the_scales_its_coefficients_enter_the_table_with() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let mut e = env("table_scales", "a0swing");
        (e.opt.machs, e.opt.alphas_deg, e.opt.alpha_mode, e.opt.iterations) = (vec![0.5], vec![0.0, 4.0], AlphaMode::Mirror, 300);
        let a0 = |out: &[CaseOutcome]| out.iter().find(|o| o.spec.alpha_deg == 0.0).and_then(|o| o.result.clone()).unwrap();
        // Without the axial coefficient of the table, the alpha 0 case of mirror mode has its normal force and moment judged on
        // the case at alpha 4, but its axial force (0.02, swinging by 2 %) on its own scale: not converged.
        let first = run_all(&e.setup(), &|_| {}).unwrap();
        let r = a0(&first);
        assert_ne!(r.convergence.status, Status::Converged, "{}", r.convergence.reason);
        assert!(r.convergence.reason.contains("CFx"), "{}", r.convergence.reason);
        assert!(!r.warnings.iter().any(|w| w.starts_with("[IY-F537]")), "{:?}", r.warnings);
        let n0 = e.calls().len();
        // With 0.43 added to the CFD axial force at the node, the stored cases are judged again, without a solver run: converged,
        // and the change is noted. done.json keeps the classification of the run.
        let add = |_: f64, _: f64| 0.43;
        let again = run_all(&RunSetup { table_axial: Some(&add), ..e.setup() }, &|_| {}).unwrap();
        assert_eq!(e.calls().len(), n0, "no case is solved again: {:?}", e.calls());
        assert!(again.iter().all(|o| o.cached), "{again:?}");
        let r = a0(&again);
        assert_eq!(r.convergence.status, Status::Converged, "{}", r.convergence.reason);
        let note = r.warnings.iter().find(|w| w.starts_with("[IY-F537]")).expect("the change is noted");
        assert!(note.contains("classified converged on the scales") && note.contains("on its own scales the run was classified limit_cycle"), "{note}");
        assert!(again.iter().all(|o| o.result.as_ref().unwrap().convergence.status == Status::Converged), "{again:?}");
        let dir = again.iter().find(|o| o.spec.alpha_deg == 0.0).unwrap().spec.dir(&e.setup().work);
        let stored: CaseResult = serde_json::from_str(&std::fs::read_to_string(dir.join("done.json")).unwrap()).unwrap();
        assert_ne!(stored.convergence.status, Status::Converged);
        // Single mode: the alpha 0 case is a node of its own; its normal force and moment keep its own scale and fail.
        e.opt.alpha_mode = AlphaMode::Single;
        let single = run_all(&RunSetup { table_axial: Some(&add), ..e.setup() }, &|_| {}).unwrap();
        assert_eq!(e.calls().len(), n0, "no case is solved again: {:?}", e.calls());
        let r = a0(&single);
        assert_ne!(r.convergence.status, Status::Converged, "{}", r.convergence.reason);
        assert!(r.convergence.reason.contains("CMy") && !r.convergence.reason.contains("CFx"), "{}", r.convergence.reason);
    }

    #[test]
    fn the_agreement_of_an_offset_case_judges_its_normal_force_and_moment_on_the_case_at_the_smallest_positive_angle() {
        // The sample rocket, RANS, Mach 0.3 alpha 0: the cold result and the converged re-solve, and the case at alpha 4.
        let cold = BodyCoeffs { cn: 0.002913417191932501, ca: 0.26070529255749975, mom: 0.0041549767972472815 };
        let warm = BodyCoeffs { cn: 0.001553961178, ca: 0.2610483502, mom: 0.0023149640778982023 };
        let (ok, text) = coefficients_agree(&cold, &warm, 1.5, None, true);
        assert!(!ok && text.contains("CN by 0.52 %"), "{text}");
        let (ok, text) = coefficients_agree(&cold, &warm, 1.5, Some(ZeroAngleScale { force: 1.170680986, cn: 1.170680986 }), true);
        assert!(ok, "{text}");
        assert!(text.contains("CN by 0.12 % of the force scale of the case at the smallest positive angle"), "{text}");
        // A CN 0.6 % of that scale apart fails.
        let off = BodyCoeffs { cn: cold.cn + 0.006 * 1.170680986, ..warm };
        assert!(!coefficients_agree(&cold, &off, 1.5, Some(ZeroAngleScale { force: 1.170680986, cn: 1.170680986 }), true).0);
    }

    #[test]
    fn a_result_recorded_under_the_hash_of_the_absolute_mesh_path_is_reused_in_its_own_work_directory() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env("absolute_hash", "ok");
        let w = e.dir.join("work");
        let s = setup_in(&e, &w);
        let out = run_all(&s, &|_| {}).unwrap();
        // Every result recorded under the hash of the text with the absolute mesh path.
        for o in &out {
            let dir = o.spec.dir(&w);
            let r = CaseResult { input_hash: case_hash(&absolute_hash_text(&s, &o.spec), "mh"), ..o.result.clone().unwrap() };
            write_done(&dir, &r).unwrap();
        }
        let n0 = e.calls().len();
        let again = run_all(&s, &|_| {}).unwrap();
        assert_eq!(e.calls().len(), n0, "{:?}", e.calls());
        // Reused, and recorded again under the hash without the work directory.
        for o in &again {
            assert!(o.cached);
            let r = read_done(&o.spec.dir(&w), &case_hash(&hash_text(&s, &o.spec), "mh"));
            assert!(r.is_some(), "{}", o.spec.dir_name());
        }
        // The two texts differ only in the work directory.
        let spec = out[0].spec;
        assert_eq!(absolute_hash_text(&s, &spec).replace(&format!("{}/", w.display()), "<work>/"), hash_text(&s, &spec));
        assert_ne!(absolute_hash_text(&s, &spec), hash_text(&s, &spec));
    }

    #[test]
    fn a_result_recorded_under_the_unrounded_hash_of_its_mesh_is_reused_and_recorded_again() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env("unrounded_mesh_hash", "ok");
        let w = e.dir.join("work");
        let s = setup_in(&e, &w);
        let out = run_all(&s, &|_| {}).unwrap();
        // The results of a mesh stamped "old" before its numbers entered its hash rounded, and stamped "mh" since: recorded under
        // the case hashes of "old", with and without the work directory in the text.
        for (k, o) in out.iter().enumerate() {
            let text = if k % 2 == 0 { hash_text(&s, &o.spec) } else { absolute_hash_text(&s, &o.spec) };
            write_done(&o.spec.dir(&w), &CaseResult { input_hash: case_hash(&text, "old"), ..o.result.clone().unwrap() }).unwrap();
        }
        let n0 = e.calls().len();
        let earlier = RunSetup { meshes: vec![MeshRef { previous: Some("old".into()), ..s.meshes[0].clone() }], ..setup_in(&e, &w) };
        let again = run_all(&earlier, &|_| {}).unwrap();
        assert_eq!(e.calls().len(), n0, "no case is solved again: {:?}", e.calls());
        // Reused, and recorded again under the hash of the mesh as it is stamped now.
        for o in &again {
            assert!(o.cached, "{}", o.spec.dir_name());
            assert!(read_done(&o.spec.dir(&w), &case_hash(&hash_text(&s, &o.spec), "mh")).is_some(), "{}", o.spec.dir_name());
        }
        // A run cut short after a part of them was recorded again: the rest is still found through the earlier hash.
        let first = again[0].spec;
        write_done(&first.dir(&w), &CaseResult { input_hash: case_hash(&hash_text(&s, &first), "old"), ..again[0].result.clone().unwrap() }).unwrap();
        assert!(run_all(&earlier, &|_| {}).unwrap().iter().all(|o| o.cached));
        assert_eq!(e.calls().len(), n0, "{:?}", e.calls());
    }

    #[test]
    fn runs_matrix_with_warm_starts_and_progress() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env("ok", "ok");
        let events = std::sync::Mutex::new(Vec::new());
        let out = run_all(&e.setup(), &|s| events.lock().unwrap().push(s)).unwrap();
        assert_eq!(out.len(), 6);
        assert!(out.iter().all(|o| o.result.as_ref().is_some_and(|r| r.converged)), "{out:?}");
        // Mock coefficients: CFz = 0.05 alpha, CMy = -0.08 alpha, L = 0.1 -> xcp = 0.08 * 0.1 / 0.05... via forces.
        let r = out[1].result.as_ref().unwrap();
        assert!((r.coeffs.cn - 0.2).abs() < 1e-9 && (r.coeffs.ca - 0.3).abs() < 1e-9);
        assert!((r.coeffs.xcp().unwrap() - 0.08 * 4.0 * 0.1 / 0.2).abs() < 1e-9);
        // The first case is cold; alpha 4 and 8 of Mach 0.5 and alpha 0 of Mach 2 are warm.
        assert!(!out[0].warm && out[1].warm && out[2].warm && out[3].warm);
        let calls = e.calls();
        assert_eq!(calls.len(), 6);
        assert_eq!(calls.iter().filter(|c| c.ends_with(" NO")).count(), 1, "{calls:?}");
        let ev = events.lock().unwrap();
        assert_eq!(ev.iter().filter(|s| matches!(s, CfdStage::CaseDone { .. })).count(), 6);
        assert!(ev.iter().any(|s| matches!(s, CfdStage::Case { .. })));
        // Restart files are removed once nothing needs them.
        assert!(!out[0].spec.dir(&e.dir.join("work")).join("restart.dat").exists());
        let pts: Vec<SolvedPoint> =
            out.iter().map(|o| SolvedPoint { mach: o.spec.mach, alpha_deg: o.spec.alpha_deg, coeffs: o.result.as_ref().map(|r| r.coeffs) }).collect();
        let (corrected, _) = crate::table::apply_alpha_mode(&pts, AlphaMode::Single);
        write_cases_csv(&e.dir.join("cases.csv"), &out, &corrected, AlphaMode::Single).unwrap();
        let csv = std::fs::read_to_string(e.dir.join("cases.csv")).unwrap();
        assert_eq!(csv.lines().count(), 7);
        assert!(csv.contains("converged"));
        // Every case is classified and the four new columns close each row. The mock history is 100 rows long, its
        // density residual falling by 0.25 orders per row to a floor of -9: converged, 8 orders from the peak of -1.
        let head: Vec<&str> = csv.lines().next().unwrap().split(',').collect();
        assert_eq!(&head[head.len() - 4..], ["convergence", "worst_equation", "worst_equation_drop", "coefficient_half_range_max"]);
        for l in csv.lines().skip(1) {
            let row: Vec<&str> = l.split(',').collect();
            assert_eq!(row.len(), head.len(), "{l}");
            assert_eq!((row[head.len() - 4], row[head.len() - 3]), ("converged", "rms[Rho]"), "{l}");
            let drop: f64 = row[head.len() - 2].parse().unwrap();
            assert!((7.9..8.1).contains(&drop) && row[head.len() - 1].parse::<f64>().unwrap() < 1e-3, "{l}");
        }
        for o in &out {
            let c = &o.result.as_ref().unwrap().convergence;
            assert!(c.rows_judged == 100 && c.equations.len() == 1 && c.status == Status::Converged, "{c:?}");
            assert_eq!(done(&e, o)["convergence"]["status"], "converged");
        }
        assert_converged_means_classified(&out);
    }

    #[test]
    fn an_euler_warm_start_is_classified_against_the_cold_start_of_its_chain() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env("ewarm", "ewarm");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        assert!(out.iter().all(|o| o.result.as_ref().is_some_and(|r| r.converged)), "{out:?}");
        assert_converged_means_classified(&out);
        let cold = &out[0].result.as_ref().unwrap().convergence;
        let warm = &out[1].result.as_ref().unwrap().convergence;
        assert!(!out[0].warm && out[1].warm);
        // The cold start peaks at -1 and drops 8 orders.
        assert_eq!((cold.status, cold.equations[0].peak), (crate::convergence::Status::Converged, Some(-1.0)), "{cold:?}");
        // The warm start begins at -4 and ends at -6.5: 2 orders from its own peak, 5 from the cold start of the chain.
        let rho = &warm.equations[0];
        assert_eq!(rho.peak, Some(-1.0), "{warm:?}");
        assert!((rho.drop.unwrap() - 5.0).abs() < 1e-9 && rho.dropped_enough(), "{rho:?}");
        assert_eq!(warm.status, crate::convergence::Status::Converged, "{}", warm.reason);
        // The chain goes on: the next warm case inherits the same peak.
        assert_eq!(out[2].result.as_ref().unwrap().convergence.equations[0].peak, Some(-1.0));
    }

    #[test]
    fn mirror_mode_runs_negative_angles() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let mut e = env("mirror", "ok");
        e.opt.alpha_mode = AlphaMode::Mirror;
        e.opt.z_mirror_mesh = false;
        e.opt.alphas_deg = vec![0.0, 4.0];
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        assert_eq!(out.len(), 6);
        let neg = out.iter().find(|o| o.spec.alpha_deg == -4.0 && o.spec.mach == 0.5).unwrap();
        assert!(neg.result.is_some() && neg.warm, "{neg:?}");
        assert!(neg.spec.dir(&e.dir.join("work")).join("done.json").exists());
        assert!(e.dir.join("work/m0.500_a-04.00").is_dir());
        // Mock: CFz = 0.05 alpha (odd), so the combination reproduces CN = 0.2 at +4 deg.
        let pts: Vec<SolvedPoint> =
            out.iter().map(|o| SolvedPoint { mach: o.spec.mach, alpha_deg: o.spec.alpha_deg, coeffs: o.result.as_ref().map(|r| r.coeffs) }).collect();
        let (corrected, asym) = crate::table::apply_alpha_mode(&pts, AlphaMode::Mirror);
        assert_eq!((corrected.len(), asym.len()), (4, 2));
        assert!((corrected.iter().find(|p| p.alpha_deg == 4.0).unwrap().coeffs.unwrap().cn - 0.2).abs() < 1e-9);
        write_cases_csv(&e.dir.join("cases.csv"), &out, &corrected, AlphaMode::Mirror).unwrap();
        let csv = std::fs::read_to_string(e.dir.join("cases.csv")).unwrap();
        assert_eq!(csv.lines().count(), 1 + 6 + 2);
        assert_eq!(csv.lines().filter(|l| l.contains(",combined,")).count(), 2);
        let width = csv.lines().next().unwrap().split(',').count();
        assert!(csv.lines().all(|l| l.split(',').count() == width), "{csv}");
    }

    #[test]
    fn resume_skips_finished_cases_and_reruns_changed_ones() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let mut e = env("resume", "ok");
        run_all(&e.setup(), &|_| {}).unwrap();
        assert_eq!(e.calls().len(), 6);
        // Second run: nothing is executed.
        std::fs::write(e.dir.join("mode"), "fail").unwrap();
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        assert!(out.iter().all(|o| o.cached && o.result.is_some()));
        assert_eq!(e.calls().len(), 6);
        // Interrupted earlier: delete one done.json -> only that case is run again.
        std::fs::write(e.dir.join("mode"), "ok").unwrap();
        let victim = out[4].spec.dir(&e.dir.join("work")).join("done.json");
        std::fs::remove_file(&victim).unwrap();
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        assert_eq!(e.calls().len(), 7);
        assert!(!out[4].cached && out[3].cached);
        // A different mesh invalidates everything.
        let setup = RunSetup { meshes: vec![MeshRef { hash: "other".into(), ..e.setup().meshes[0].clone() }], ..e.setup() };
        let n0 = e.calls().len();
        run_all(&setup, &|_| {}).unwrap();
        assert_eq!(e.calls().len(), n0 + 6);
        e.opt.cfl = 3.0;
        run_all(&e.setup(), &|_| {}).unwrap();
        assert_eq!(e.calls().len(), n0 + 12);
    }

    #[test]
    fn a_failed_case_is_classified_from_the_history_and_the_log_it_left() {
        use crate::convergence::Status;
        let e = env("assess", "ok");
        let setup = e.setup();
        let spec = CaseSpec::new(0.5, 4.0);
        let dir = spec.dir(&setup.work);
        std::fs::create_dir_all(&dir).unwrap();
        // Nothing written: nothing to say.
        let c = assess_failed(&setup, &spec);
        assert!(c.status == Status::Unknown && c.reason.contains("no history"), "{c:?}");
        // A converged Euler history (real SU2 output, Basic Finner M 2 alpha 4) of a case that failed for another reason.
        let history = include_str!("../tests/data/convergence/euler_converged.csv");
        std::fs::write(dir.join("history.csv"), history).unwrap();
        std::fs::write(dir.join("su2.log"), "Iteration 150 done\nExit Success (SU2_CFD)\n").unwrap();
        let c = assess_failed(&setup, &spec);
        assert_eq!((c.status, c.rows_judged), (Status::Converged, 152), "{}", c.reason);
        // SU2 stopping on a diverging solution decides, whatever the history shows.
        std::fs::write(dir.join("su2.log"), "Iteration 151\nSU2 has diverged. (Residual > 10^20 or NaN)\n").unwrap();
        let c = assess_failed(&setup, &spec);
        assert!(c.status == Status::Diverged && c.reason.contains("SU2 stopped on a diverging solution"), "{c:?}");
        assert_eq!(c.rows_judged, 152);
        assert!(!c.equations.is_empty(), "the evidence is kept");
        // Only the RANS startup stage left a history: classified from it, with the log of the startup.
        std::fs::remove_file(dir.join("history.csv")).unwrap();
        std::fs::write(dir.join("history_startup.csv"), include_str!("../tests/data/convergence/rans_sa_falling_startup.csv")).unwrap();
        std::fs::write(dir.join("su2_startup.log"), "Residual > 10^20\n").unwrap();
        let c = assess_failed(&setup, &spec);
        assert!(c.status == Status::Diverged && c.rows_judged == 500, "{c:?}");
        // The final stage is measured from the peaks of the startup stage it started from.
        std::fs::write(dir.join("history.csv"), include_str!("../tests/data/convergence/rans_sa_falling.csv")).unwrap();
        std::fs::write(dir.join("su2.log"), "Maximum number of iterations reached\n").unwrap();
        let c = assess_failed(&setup, &spec);
        assert!(c.status.is_unconverged() && c.rows_judged == 605, "{c:?}");
        // A final stage that starts low is measured from the peak of the startup stage it was restarted from.
        let rows = |from: f64, to: f64| {
            let head = "\"Inner_Iter\",\"rms[Rho]\",\"CFx\",\"CFz\",\"CMy\"\n".to_string();
            (0..60).fold(head, |t, i| t + &format!("{i},{},0.3,0.2,-0.3\n", from + (to - from) * i as f64 / 59.0))
        };
        std::fs::write(dir.join("history.csv"), rows(-5.0, -9.0)).unwrap();
        std::fs::write(dir.join("history_startup.csv"), rows(0.0, -5.0)).unwrap();
        let c = assess_failed(&setup, &spec);
        assert_eq!(c.equations[0].peak, Some(0.0), "{c:?}");
        std::fs::remove_file(dir.join("history_startup.csv")).unwrap();
        assert_eq!(assess_failed(&setup, &spec).equations[0].peak, Some(-5.0));
    }

    #[test]
    fn failures_are_recorded_not_fatal() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env("fail", "fail");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        assert_eq!(out.len(), 6);
        assert!(out.iter().all(|o| o.result.is_none()));
        let msg = out[0].error.as_ref().unwrap();
        assert!(msg.contains("exited") && msg.contains("boom"), "{msg}");
        assert!(!out[0].spec.dir(&e.dir.join("work")).join("done.json").exists());
        // No history was written: nothing to classify.
        assert!(out.iter().all(|o| o.convergence().status == crate::convergence::Status::Unknown && o.convergence().reason.contains("no history")));
        // After a failure the dependants start cold.
        assert_eq!(e.calls().iter().filter(|c| c.ends_with(" NO")).count(), 6);
        // Every failed case left its record: the error, and the classification of the history it left (none here).
        for o in &out {
            let rec = crate::case::read_failed(&o.spec.dir(&e.dir.join("work"))).expect("a failed case leaves failed.json");
            assert!(rec.error.contains("boom") && rec.convergence.status == Status::Unknown, "{rec:?}");
            assert_eq!((rec.mach, rec.alpha_deg), (o.spec.mach, o.spec.alpha_deg));
        }
    }

    #[test]
    fn the_record_of_a_failed_case_does_not_make_it_a_no_op_on_the_next_run() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        // Every case ends with a density that is not a number: diverged, failed, classified from the history it left.
        let e = env("failrec", "nan");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        assert!(out.iter().all(|o| o.result.is_none()));
        let dir = out[0].spec.dir(&e.dir.join("work"));
        let rec = crate::case::read_failed(&dir).expect("a failed case leaves failed.json");
        assert!(rec.error.starts_with("[IY-F119] not converged") && rec.error.contains("classified diverged"), "{}", rec.error);
        assert_eq!((rec.convergence.status, rec.convergence.rows_judged), (Status::Diverged, 100), "{:?}", rec.convergence);
        let setup = e.setup();
        let want = case_hash(&hash_text(&setup, &out[0].spec), &setup.mesh_for(out[0].spec.mach).hash);
        assert_eq!(rec.input_hash, want);
        assert!(!dir.join("done.json").exists() && e.calls().len() == 6);
        // The same configuration, run again with a solver that works: the six cases run (the record did not stand in for a
        // result), the record is removed when a case starts, and the results are there.
        std::fs::write(e.dir.join("mode"), "ok").unwrap();
        let again = run_all(&e.setup(), &|_| {}).unwrap();
        assert_eq!(e.calls().len(), 12, "every failed case ran again");
        assert!(again.iter().all(|o| !o.cached && o.result.as_ref().is_some_and(|r| r.converged)));
        assert!(crate::case::read_failed(&dir).is_none() && dir.join("done.json").exists());
        // And a finished case is a no-op as before.
        let third = run_all(&e.setup(), &|_| {}).unwrap();
        assert!(third.iter().all(|o| o.cached) && e.calls().len() == 12);
    }

    /// `result.converged` implies that the classification of the case is `converged`, whatever ended the case.
    fn assert_converged_means_classified(out: &[CaseOutcome]) {
        for o in out.iter().filter_map(|o| o.result.as_ref()) {
            assert!(!o.converged || o.convergence.status == Status::Converged, "converged = true with {:?}: {}", o.convergence.status, o.convergence.reason);
        }
    }

    #[test]
    fn a_case_at_the_end_of_the_run_is_kept_with_its_classification_unless_it_diverged() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        // `stall`: the density falls from -1 to -1.6 in 30 rows (0.3 orders over the last window, still falling), the
        // coefficients are constant. The run ended at the end of its history; the classification is `unfinished`, and a
        // case in that state is kept: accepted, not converged, the coefficients averaged over the last rows, with the
        // classification in the warning.
        let e = env("stall", "stall");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        assert!(out.iter().all(|o| o.result.is_some()), "{:?}", out.iter().map(|o| o.error.clone()).collect::<Vec<_>>());
        let r = out[1].result.as_ref().unwrap();
        assert!(!r.converged && !r.limit_cycle && (r.coeffs.cn - 0.2).abs() < 1e-9, "{r:?}");
        assert_eq!((r.convergence.status, r.convergence.rows_judged), (Status::Unfinished, 30), "{}", r.convergence.reason);
        assert!(
            r.warnings.iter().any(|w| w.starts_with("[IY-F529]") && w.contains("classified unfinished") && w.contains("averaged over the last 7 iterations")),
            "{r:?}"
        );
        assert_eq!(done(&e, &out[1])["convergence"]["status"], "unfinished");
        assert_converged_means_classified(&out);
        // The table builder and the quality map get the status of the kept case.
        let raw = crate::quality::raw_cases(&out);
        assert!(raw.iter().all(|c| c.has_result && c.status == aero::quality::Convergence::Unfinished), "{raw:?}");
        let mut csv_out = out.clone();
        csv_out.truncate(2);
        write_cases_csv(&e.dir.join("kept.csv"), &csv_out, &[], AlphaMode::Single).unwrap();
        let csv = std::fs::read_to_string(e.dir.join("kept.csv")).unwrap();
        let row: Vec<&str> = csv.lines().nth(2).unwrap().split(',').collect();
        assert_eq!((row[2], row[row.len() - 4], row[row.len() - 3]), ("accepted", "unfinished", "rms[Rho]"), "{csv}");
        // The target of -12 is never reached (the density floors at -9) but the classification is converged: accepted, not
        // converged (the stop rule asks for the target, or for the practical convergence of a stop decision).
        let mut e = env("accept", "ok");
        e.opt.convergence = 1e-12;
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[1].result.as_ref().expect("accepted");
        assert!(!r.converged && (r.coeffs.cn - 0.2).abs() < 1e-9 && r.convergence.status == Status::Converged, "{r:?}");
        assert_converged_means_classified(&out);
        // Coefficients that alternate with a density that still falls: kept as unfinished, with the criterion in the reason.
        let mut e = env("unstable", "unstable");
        e.opt.convergence = 1e-12;
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let a4 = out.iter().find(|o| o.spec.alpha_deg == 4.0).unwrap();
        let r = a4.result.as_ref().unwrap_or_else(|| panic!("{:?}", a4.error));
        assert!(!r.converged && r.convergence.status == Status::Unfinished, "{r:?}");
        assert!(r.convergence.reason.contains("coefficients not steady"), "{}", r.convergence.reason);
        // A history with a density that is not a number is diverged: failed, classified from the history it left.
        let e = env("diverged", "nan");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        assert!(out.iter().all(|o| o.result.is_none()));
        let msg = out[0].error.as_ref().unwrap();
        assert!(msg.starts_with("[IY-F119] not converged (iteration limit): classified diverged") && msg.contains("is not finite"), "{msg}");
        let c = out[0].convergence();
        assert!(c.status == Status::Diverged && c.rows_judged == 100, "{c:?}");
        assert!(out.iter().all(|o| !done_path(&e, o).exists()), "a failed case has no done.json");
        let raw = crate::quality::raw_cases(&out);
        assert!(raw.iter().all(|c| !c.has_result && c.status == aero::quality::Convergence::Diverged), "{raw:?}");
        write_cases_csv(&e.dir.join("failed.csv"), &out[..1], &[], AlphaMode::Single).unwrap();
        let csv = std::fs::read_to_string(e.dir.join("failed.csv")).unwrap();
        let row: Vec<&str> = csv.lines().nth(1).unwrap().split(',').collect();
        assert_eq!((row[2], row[row.len() - 4]), ("failed", "diverged"), "{csv}");
    }

    /// A case that ends without a stop decision: the same classification decides at the iteration limit and at SU2's own stop.
    #[test]
    fn the_outcome_at_the_limit_follows_the_status_of_the_classification() {
        let c = |status| Classification { status, reason: "why".into(), ..Default::default() };
        for kept in [Status::Converged, Status::Unfinished, Status::Stalled, Status::LimitCycle] {
            assert_eq!(limit_outcome(&c(kept)), Ok(()), "{kept:?}");
        }
        assert_eq!(limit_outcome(&c(Status::Diverged)), Err("classified diverged: why".to_string()));
        assert!(limit_outcome(&c(Status::Unknown)).unwrap_err().starts_with("classified unknown"));
    }

    #[test]
    fn missing_history_is_a_failure() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let mut e = env("nohist", "ok");
        // a solver that exits successfully without writing anything (/bin/true is not on macOS)
        let quiet = e.dir.join("su2_quiet.sh");
        std::fs::write(&quiet, "#!/bin/sh\nexit 0\n").unwrap();
        std::fs::set_permissions(&quiet, std::fs::Permissions::from_mode(0o755)).unwrap();
        e.tools.su2.path = Some(quiet);
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        assert!(out.iter().all(|o| o.error.as_ref().is_some_and(|m| m.contains("no history"))));
    }
    /// Mock SU2 for RANS: startup stage (`CONV_FILENAME= history_startup`) with peaks rho -1, nu -4; final stage
    /// cold from -2 / -5 (or a limit cycle, or weak: falling 0.03 orders per row, short of the 2 orders), warm from -4.5 /
    /// -6.5. Modes: ok | cycle | weak | cycle_div (a limit cycle of the forces whose SA residual climbs back over the cold peak: the
    /// classification is diverged) | stall_div (the same with a stalled density) | warmdiv (the warm stages only) |
    /// warmfail | thick (y+ 4) |
    /// sdiverge / sabort (the startup diverges unless conservative; sabort ends like SU2's own "Residual > 10^20"
    /// abort) | sdiverge2 (the startup always diverges) |
    /// diverge (the cold second-order stage diverges unless conservative) | diverge2 (always) | kill9 (SIGKILL in
    /// the cold second-order stage) |
    /// warmsa / warmsa2 (the SA residual of every warm second-order stage climbs from row 20, which the divergence rule of the
    /// runner kills; warmsa cures it with `CFL_REDUCTION_TURB` in the input, warmsa2 does not) |
    /// coldstall_sa / coldstall_sa2 / coldstall_sadiffer (as coldstall / coldstall_differ for the cold case, and the re-solve of alpha 0
    /// is the warm stage whose SA residual climbs: coldstall_sa and coldstall_sadiffer cure it with `CFL_REDUCTION_TURB`, coldstall_sa2
    /// does not; with coldstall_sadiffer the cured re-solve ends at CFx 0.31). The climb is 0.4 orders per row without that line and 0.5
    /// with it, so that the reasons of two kills differ. |
    /// coldstall_cndiffer (as coldstall; the re-solve of alpha 0 ends at CFz 0.003, the same CFx) | warmstall (the warm start of
    /// alpha 4 of Mach 0.5 from alpha 0 stalls 2 orders below the cold startup peak; from another case it converges).
    ///
    /// Every start is recorded in `calls` ("mach aoa conv solution"), `stages` ("mach aoa conv cons=0|1", with " at=1" when the
    /// second-order stage with the normal CFL limit sets `CFL_REDUCTION_TURB`: the warm retry; `cons=1` is the CFL limit 20) and `cfgs`
    /// (a "== mach aoa conv solution" line, then the input).
    const MOCK_RANS: &str = r#"#!/bin/sh
cfg=$1
rf=$(grep '^RESTART_FILENAME' $cfg | cut -d' ' -f2)
mode=$(cat "$(dirname "$0")/mode")
#FILES#
# SIGTERM: the runner ends a diverged run with it (the run ends at once). The slow mode behaves like SU2 8.3: a flag, and the
# next iteration ends the run after writing every file anew.
stop=0
live=0; case "$mode" in slow|stall_live|stall_trans) live=1;; esac
if [ $live = 1 ] || [ "$mode" = flip ]; then trap 'stop=1' TERM; else trap 'exit 1' TERM; fi
freq=$(grep '^OUTPUT_WRT_FREQ' $cfg | cut -d' ' -f2)
mach=$(grep '^MACH_NUMBER' $cfg | cut -d' ' -f2)
aoa=$(grep '^AOA' $cfg | cut -d' ' -f2)
sol=$(grep '^SOLUTION_FILENAME' $cfg | cut -d' ' -f2)
conv=$(grep '^CONV_FILENAME' $cfg | cut -d' ' -f2)
echo "$mach $aoa $conv ${sol:-none}" >> "$(dirname "$0")/calls"
{ echo "== $mach $aoa $conv ${sol:-none}"; cat $cfg; } >> "$(dirname "$0")/cfgs"
case "$sol" in ../*) warm=1;; *) warm=0;; esac
cons=0; grep -q '^CFL_ADAPT_PARAM=.*, 20.0 )' $cfg && cons=1
# the warm retry: a second-order stage with the normal CFL limit that sets the CFL of the SA equation (the startup stage and the
# conservative stage set it as well)
at=0; [ "$conv" = history ] && [ $cons = 0 ] && grep -q '^CFL_REDUCTION_TURB' $cfg && at=1
atmark=""; [ $at = 1 ] && atmark=" at=1"
echo "$mach $aoa $conv cons=$cons$atmark" >> "$(dirname "$0")/stages"
[ "$mode" = kill9 ] && [ "$conv" = history ] && [ $warm = 0 ] && kill -9 $$
if [ "$conv" = history ] && [ $warm = 1 ]; then
  [ "$mode" = warmfail ] && { echo "Error: warm boom" >&2; exit 1; }
  grep -q Nu_Tilde "$sol" || { echo "Error: no SA variable in the restart" >&2; exit 1; }
fi
case "$mode" in markers*) mk=1;; *) mk=0;; esac
# coldstall / coldstall_differ: the cold final stage of alpha 0 ends at a floor 2.4 orders below the peak of its startup (-1); a warm
# start of alpha 0 (the re-solve from its neighbour) starts high (+1) and ends at the same floor, with CFx 0.31 in coldstall_differ;
# coldspike: the cold final stage ends at a floor 3.2 orders below that peak with a spike to 2.9 orders every 5th row from row 15
# (the median drop clears 3 orders, the largest residual of the last 20 rows does not)
# coldstall_cndiffer: as coldstall, and the re-solve ends at CFz 0.003 (a normal force beyond the tolerance, the axial force the same)
cs=0; case "$mode" in coldstall|coldstall_differ|coldstall_cndiffer|coldspike|coldstall_sa|coldstall_sa2|coldstall_sadiffer) cs=1;; esac
# warmstall: the warm start of alpha 4 from alpha 0 ends at a floor 2 orders below the peak of the cold startup (-1): a stall; started
# from another case it converges
ws=0; [ "$mode" = warmstall ] && [ $warm = 1 ] && [ "$aoa" = 4.000000 ] && [ "$sol" = ../m0.500_a00.00/restart.dat ] && ws=1
# warmsa / warmsa2 (every warm stage) and coldstall_sa / coldstall_sa2 / coldstall_sadiffer (the re-solve of alpha 0): the SA residual
# climbs from row 20 of a warm second-order stage. warmsa, coldstall_sa and coldstall_sadiffer cure it with the CFL of the SA equation
# in the input; warmsa2 and coldstall_sa2 do not, and the climb of their stage that has that line is steeper, so that the two kills differ.
sa=0
if [ "$conv" = history ] && [ $warm = 1 ]; then
  case "$mode" in
    warmsa|warmsa2) sa=1;;
    coldstall_sa|coldstall_sa2|coldstall_sadiffer) [ "$aoa" = 0.000000 ] && sa=1;;
  esac
  case "$mode" in warmsa|coldstall_sa|coldstall_sadiffer) [ $at = 1 ] && sa=0;; esac
fi
sarate=0.4; [ $at = 1 ] && sarate=0.5
# The history appears at once when the run is complete (except the slow mode), so the runner's once-a-second poll
# never judges a part of it: the outcome does not depend on the timing (as with a real run, whose early stop the
# slow mode tests).
hf=$conv.csv.part; [ $live = 1 ] && [ "$conv" = history ] && hf=$conv.csv
case "$mode" in cycle|markers_cycle|cycle_div) cyc=1;; *) cyc=0;; esac
# cycle_div / stall_div (cold) and warmdiv (warm): the verdict is a limit cycle / a stall, and the classification is diverged
divp=0; case "$mode$warm" in cycle_div0|stall_div0|stall_live0|stall_trans0|warmdiv1) divp=1;; esac
if [ $mk = 1 ]; then echo '"Inner_Iter","rms[Rho]","rms[nu]","CFx","CFz","CMy","CFx(wall)","CFx(base)"' > $hf
else
  xh=""; [ $divp = 1 ] && [ "$conv" = history ] && xh=',"rms[RhoE]"'
  echo '"Inner_Iter","rms[Rho]","rms[nu]","CFx","CFz","CMy"'"$xh" > $hf
fi
# coldstall with a file resolve_expect next to the script: a re-solve (the warm start of alpha 0) waits up to 3 s until as many
# re-solves have started as the file names, and writes to resolve_seen whether they met ("together") or it waited alone
if [ $cs = 1 ] && [ $warm = 1 ] && [ "$aoa" = 0.000000 ] && [ "$conv" = history ] && [ -f "$(dirname "$0")/resolve_expect" ]; then
  d=$(dirname "$0"); echo "$mach" >> "$d/resolve_started"; want=$(cat "$d/resolve_expect"); t=0
  while [ $(wc -l < "$d/resolve_started") -lt $want ] && [ $t -lt 30 ]; do sleep 0.1; t=$((t+1)); done
  if [ $t -lt 30 ]; then echo "$mach together" >> "$d/resolve_seen"; else echo "$mach alone" >> "$d/resolve_seen"; fi
fi
nrows=40; [ "$mode" = slow ] && [ "$conv" = history ] && nrows=400; case "$mode" in stall_live|stall_trans) [ "$conv" = history ] && nrows=120;; esac
i=0
while [ $i -lt $nrows ]; do
  if [ "$conv" = history_startup ]; then r=$(echo "-1.0 - 0.05*$i" | bc -l); nu=$(echo "-4.0 - 0.05*$i" | bc -l)
  elif [ $cs = 1 ] && [ $warm = 1 ] && [ "$aoa" = 0.000000 ]; then
    r=$(echo "a = 1.0 - 0.2*$i; if (a < -3.4) a = -3.4; a" | bc -l); nu=$(echo "a = -1.0 - 0.2*$i; if (a < -6.4) a = -6.4; a" | bc -l)
  elif [ $cs = 1 ] && [ $warm = 0 ]; then
    r=$(echo "a = -2.0 - 0.2*$i; if (a < -3.4) a = -3.4; a" | bc -l); nu=$(echo "a = -5.0 - 0.2*$i; if (a < -6.4) a = -6.4; a" | bc -l)
    if [ "$mode" = coldspike ]; then
      r=$(echo "a = -2.0 - 0.2*$i; if (a < -4.2) a = -4.2; a" | bc -l); [ $i -ge 15 ] && [ $((i % 5)) = 0 ] && r=-3.9
    fi
  elif [ $ws = 1 ]; then
    r=$(echo "a = -2.0 - 0.2*$i; if (a < -3.0) a = -3.0; a" | bc -l); nu=$(echo "a = -5.0 - 0.2*$i; if (a < -6.0) a = -6.0; a" | bc -l)
  elif [ $warm = 1 ]; then r=$(echo "-4.5 - 0.1*$i" | bc -l); nu=$(echo "-6.5 - 0.1*$i" | bc -l)
  elif [ "$mode" = weak ]; then r=$(echo "-2.0 - 0.03*$i" | bc -l); nu=$(echo "-5.0 - 0.03*$i" | bc -l)
  elif [ $cyc = 1 ]; then r=$(echo "-2.0 - 0.08*$i" | bc -l); nu=$(echo "-5.0 - 0.02*$i" | bc -l)
  else r=$(echo "-2.0 - 0.2*$i" | bc -l); nu=$(echo "-5.0 - 0.2*$i" | bc -l)
  fi
  if [ "$conv" = history ] && [ $warm = 0 ] && [ $i -ge 20 ] && { [ "$mode" = diverge2 ] || { [ "$mode" = diverge ] && [ $cons = 0 ]; }; }; then
    nu=$(echo "-9.0 + 0.5*($i - 20)" | bc -l)
  fi
  # a warm second-order stage whose SA residual climbs (see $sa above): from its value at row 20, `sarate` orders per row
  if [ $sa = 1 ] && [ $i -ge 20 ]; then
    [ $i -eq 20 ] && nu20=$nu
    nu=$(echo "$nu20 + $sarate*($i - 20)" | bc -l)
  fi
  # Classified diverged, which the runner's own divergence rule (the density and SA residuals, the forces) does not see: the energy
  # residual falls to -6.5 at row 25 and climbs back to -0.9, far above the level it needs
  xv=""
  if [ "$conv" = history ] && [ $divp = 1 ]; then
    if [ $i -lt 25 ]; then e=$(echo "-2.0 - 0.18*$i" | bc -l); else e=$(echo "-6.5 + 0.4*($i - 25)" | bc -l); fi
    xv=",$e"
    case "$mode" in stall_div|stall_live|stall_trans) r=-2.0;; esac
    [ "$mode" = stall_trans ] && [ $i -ge 45 ] && { e=$(echo "1.5 - 0.5*($i - 45)" | bc -l); xv=",$e"; }
  fi
  # startup divergence: the SA residual climbs (sample rocket at M 2 on the 8 mm mesh); "abort" ends like SU2 itself
  if [ "$conv" = history_startup ] && [ $i -ge 20 ] && { [ "$mode" = sdiverge2 ] || { [ "$mode" = sdiverge ] && [ $cons = 0 ]; } || { [ "$mode" = sabort ] && [ $cons = 0 ]; }; }; then
    nu=$(echo "-6.0 + 0.5*($i - 20)" | bc -l)
    if [ "$mode" = sabort ] && [ $i -ge 30 ]; then
      mv $hf $conv.csv; echo "SU2 has diverged. (Residual > 10^20 detected)."; exit 1
    fi
  fi
  fx=0.3; fz=$(echo "$aoa * 0.05" | bc -l); my=$(echo "0 - $aoa * 0.08" | bc -l)
  case "$mode" in coldstall_differ|coldstall_sadiffer) [ $warm = 1 ] && [ "$aoa" = 0.000000 ] && fx=0.31;; esac
  [ "$mode" = coldstall_cndiffer ] && [ $warm = 1 ] && [ "$aoa" = 0.000000 ] && fz=0.003
  if [ "$conv" = history ] && { { [ "$mode" = cycle ] && [ $warm = 0 ]; } || [ "$mode" = cycle_div ] || [ "$mode$warm" = warmdiv1 ]; }; then par=$((i % 2)); fx=$(echo "0.3 + $par * 0.002" | bc -l); fi
  if [ $mk = 1 ]; then
    # wall 0.2 (drifting 1e-6 per row, 0.002 apart in the cycle), base 0.1 + 0.05 for the total
    wx=$(echo "0.2 + $i * 0.000001" | bc -l); bx=0.1
    if [ "$mode" = markers_cycle ] && [ "$conv" = history ] && [ $warm = 0 ]; then wx=$(echo "0.2 + $((i % 2)) * 0.002" | bc -l); fi
    fx=$(echo "$wx + $bx" | bc -l)
    echo "$i,$r,$nu,$fx,$fz,$my,$wx,$bx" >> $hf
  else
    echo "$i,$r,$nu,$fx,$fz,$my$xv" >> $hf
  fi
  if [ $live = 1 ] && [ "$conv" = history ]; then
    # periodic output (OUTPUT_WRT_FREQ) after the history row of the iteration, then the next iteration
    [ $i -gt 0 ] && [ $(( i % freq )) -eq 0 ] && write_files 2 0 1.0 $i
    [ $stop = 1 ] && { write_files 2 0 1.0 $i; exit 0; }
    sleep 0.02
  fi
  i=$((i+1))
done
if [ "$mode" = flip ] && [ "$conv" = history ] && [ $warm = 0 ]; then
  # converged rows at once (the runner decides to stop), then rows that would be rejected on their own
  mv $hf $conv.csv; hf=$conv.csv
  t=0; while [ $stop = 0 ] && [ $t -lt 60 ]; do sleep 0.1; t=$((t+1)); done
  while [ $i -lt 70 ]; do echo "$i,$r,$nu,0.3$((5 * (i % 2))),$fz,$my" >> $hf; i=$((i+1)); done
fi
yp=1.0; [ "$mode" = thick ] && yp=4.0
write_files 2 0 $yp $((i - 1))
[ "$hf" != "$conv.csv" ] && mv $hf $conv.csv
exit 0
"#;

    fn env_rans(name: &str, mode: &str) -> Env {
        let mut e = env(name, mode);
        let script = e.dir.join("su2_mock_rans.sh");
        std::fs::write(&script, mock(MOCK_RANS)).unwrap();
        std::fs::set_permissions(&script, std::fs::Permissions::from_mode(0o755)).unwrap();
        e.tools = tools_with(&script);
        e.opt = CfdOptions { min_iterations: 20, stable_window: 10, iterations: 100, ..CfdOptions { model: FlowModel::Rans, ..e.opt.clone() } };
        e
    }

    fn done_path(e: &Env, o: &CaseOutcome) -> PathBuf {
        o.spec.dir(&e.dir.join("work")).join("done.json")
    }

    fn done(e: &Env, o: &CaseOutcome) -> serde_json::Value {
        serde_json::from_str(&std::fs::read_to_string(done_path(e, o)).unwrap()).unwrap()
    }

    /// A RANS table of Mach 0.5, alpha 0 and 4, with the mock in `mode`.
    fn env_cold(name: &str, mode: &str) -> Env {
        let mut e = env_rans(name, mode);
        e.opt.machs = vec![0.5];
        e.opt.alphas_deg = vec![0.0, 4.0];
        e
    }

    #[test]
    fn a_cold_rans_case_that_stalls_short_of_its_startup_peak_is_solved_again_from_its_converged_neighbour() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env_cold("cold_stall", "coldstall");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[0].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[0].error));
        assert!(r.converged && !r.stalled && r.convergence.status == Status::Converged, "{r:?}");
        assert!(
            r.warnings.iter().any(|w| w.starts_with("[IY-F535] the cold start stalled 2.4 orders below the peak of its startup")
                && w.contains("solved again from the converged case m0.500_a04.00")),
            "{r:?}"
        );
        assert!(out[0].warm && out[1].result.as_ref().is_some_and(|r| r.converged));
        // alpha 0 cold (startup and final stage), alpha 4 warm from it, alpha 0 again warm from alpha 4.
        let calls = e.calls();
        assert_eq!(calls.len(), 4, "{calls:?}");
        assert_eq!(calls[3], "0.500000 0.000000 history ../m0.500_a04.00/restart.dat");
        // The cold run is kept under its own names; no restart file is left at the end.
        let dir = out[0].spec.dir(&e.dir.join("work"));
        for f in ["case_cold.cfg", "su2_cold.log", "history_cold.csv", "history_startup_cold.csv", "done_cold.json"] {
            assert!(dir.join(f).exists(), "{f}");
        }
        let cold: CaseResult = serde_json::from_str(&std::fs::read_to_string(dir.join("done_cold.json")).unwrap()).unwrap();
        assert!(cold.stalled && !cold.converged && cold.residual_drop.is_some_and(|d| (d - 2.4).abs() < 1e-6), "{cold:?}");
        assert!(!dir.join("restart.dat").exists() && !out[1].spec.dir(&e.dir.join("work")).join("restart.dat").exists());
        assert_converged_means_classified(&out);
    }

    #[test]
    fn cold_stalls_of_different_mach_numbers_are_checked_side_by_side() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let mut e = env_rans("cold_parallel", "coldstall");
        e.opt.machs = vec![0.5, 2.0];
        e.opt.alphas_deg = vec![0.0, 4.0];
        e.opt.parallel_cases = 2;
        // Each re-solve waits (up to 3 s) for the other to start.
        std::fs::write(e.dir.join("resolve_expect"), "2").unwrap();
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        for o in out.iter().filter(|o| o.spec.alpha_deg == 0.0) {
            assert!(o.result.as_ref().is_some_and(|r| r.converged && r.warnings.iter().any(|w| w.starts_with("[IY-F535]"))), "{o:?}");
        }
        let seen = std::fs::read_to_string(e.dir.join("resolve_seen")).unwrap();
        assert_eq!(seen.lines().filter(|l| l.ends_with(" together")).count(), 2, "{seen}");
    }

    #[test]
    fn a_cold_stall_whose_median_drop_clears_three_orders_but_whose_level_does_not_is_checked() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env_cold("cold_spike", "coldspike");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[0].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[0].error));
        // The cold run stalled with a median drop of 3.2 orders (above 3) and a 20-row drop of 2.9 (short of 3): checked.
        let dir = out[0].spec.dir(&e.dir.join("work"));
        let cold: CaseResult = serde_json::from_str(&std::fs::read_to_string(dir.join("done_cold.json")).unwrap()).unwrap();
        assert!(cold.stalled && cold.residual_drop.is_some_and(|d| d > 3.0), "{cold:?}");
        assert!(r.converged && r.warnings.iter().any(|w| w.starts_with("[IY-F535] the cold start stalled 2.9 orders below")), "{r:?}");
    }

    #[test]
    fn a_re_solve_whose_coefficients_differ_leaves_the_cold_result_and_says_so() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env_cold("cold_differ", "coldstall_differ");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[0].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[0].error));
        // The re-solve converged at CFx 0.31 against 0.30: 3.3 % of the force scale, beyond 0.5 %.
        assert!(!r.converged && r.stalled && !out[0].warm, "{r:?}");
        assert!(
            r.warnings.iter().any(|w| w.starts_with("[IY-F536] the cold start stalled 2.4 orders below the peak of its startup")
                && w.contains("CA differs by 3.33 % of the force scale")),
            "{r:?}"
        );
        let dir = out[0].spec.dir(&e.dir.join("work"));
        for f in ["case_warm.cfg", "su2_warm.log", "history_warm.csv", "done_warm.json", "history.csv", "history_startup.csv"] {
            assert!(dir.join(f).exists(), "{f}");
        }
        assert!(!dir.join("done_cold.json").exists());
        assert_eq!(done(&e, &out[0])["stalled"], true);
    }

    #[test]
    fn a_cold_stall_of_an_earlier_run_is_checked_with_its_neighbour_solved_again() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env_cold("cold_cached", "coldstall");
        run_all(&e.setup(), &|_| {}).unwrap();
        // Make the table one of an earlier run: alpha 0 holds its stalled cold result without a re-check, no restart file is left.
        let dir = e.dir.join("work/m0.500_a00.00");
        for (kept, name) in [("done_cold.json", "done.json"), ("history_cold.csv", "history.csv"), ("history_startup_cold.csv", "history_startup.csv")] {
            std::fs::rename(dir.join(kept), dir.join(name)).unwrap();
        }
        let n0 = e.calls().len();
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        // alpha 0 cold again, alpha 4 warm from it (its restart was gone), the re-solve of alpha 0.
        assert_eq!(e.calls().len(), n0 + 4, "{:?}", e.calls());
        let r = out[0].result.as_ref().unwrap();
        assert!(r.converged && r.warnings.iter().any(|w| w.starts_with("[IY-F535]")), "{r:?}");
        // Checked once: a third run reuses everything.
        let n1 = e.calls().len();
        run_all(&e.setup(), &|_| {}).unwrap();
        assert_eq!(e.calls().len(), n1);
    }

    /// A RANS table of Mach 0.5, alpha 0 and +-4 in `mirror` mode, with the mock in `mode`.
    fn env_mirror(name: &str, mode: &str) -> Env {
        let mut e = env_cold(name, mode);
        e.opt.alpha_mode = AlphaMode::Mirror;
        e.opt.z_mirror_mesh = false;
        e
    }

    #[test]
    fn the_re_solve_of_alpha_0_of_a_mirror_table_with_both_signs_is_judged_on_the_axial_force_alone_unless_full_is_asked_for() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        // The re-solve ends at CFz 0.003: 1 % of the force scale of alpha 4, beyond the 0.5 %; CA and the moment agree.
        let e = env_mirror("cold_mirror_table", "coldstall_cndiffer");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        assert_eq!(out.iter().map(|o| o.spec.alpha_deg).collect::<Vec<_>>(), vec![0.0, 4.0, -4.0]);
        let r = out[0].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[0].error));
        assert!(r.converged && out[0].warm && (r.coeffs.cn - 0.003).abs() < 1e-9, "{r:?}");
        assert!(
            r.warnings.iter().any(|w| w.starts_with("[IY-F535] the cold start stalled 2.4 orders below the peak of its startup")
                && w.contains("CA differs by 0.00 % of the force scale; the table does not read the normal force and moment")
                && w.contains("so they are not compared: CN differs by 1.00 % of the force scale of the case at the smallest positive angle")),
            "{r:?}"
        );
        assert_eq!(e.calls()[4], "0.500000 0.000000 history ../m0.500_a04.00/restart.dat");
        // `full` compares the normal force and the moment as well: the cold result is kept.
        let mut e = env_mirror("cold_mirror_full", "coldstall_cndiffer");
        e.opt.recheck_match = crate::config::RecheckMatch::Full;
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[0].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[0].error));
        assert!(!r.converged && r.stalled && !out[0].warm && r.coeffs.cn.abs() < 1e-9, "{r:?}");
        assert!(
            r.warnings.iter().any(|w| w.starts_with("[IY-F536] the cold start stalled 2.4 orders below the peak of its startup")
                && w.contains("CN by 1.00 % of the force scale of the case at the smallest positive angle")
                && !w.contains("not compared")),
            "{r:?}"
        );
        // Without the case at -4 the table subtracts the alpha-0 normal force at 4 (an angle whose pair lacks a side): the default
        // compares it as well.
        let e = env_cold("cold_mirror_one_side", "coldstall_cndiffer");
        let e = Env { opt: CfdOptions { alpha_mode: AlphaMode::Mirror, z_mirror_mesh: true, ..e.opt.clone() }, ..e };
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        assert_eq!(out.len(), 2);
        let r = out[0].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[0].error));
        assert!(!r.converged && r.warnings.iter().any(|w| w.starts_with("[IY-F536]") && !w.contains("not compared")), "{r:?}");
    }

    #[test]
    fn a_re_check_of_an_earlier_run_is_judged_again_with_the_options_of_this_run_and_nothing_is_solved_again() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env_mirror("cold_rejudge", "coldstall_cndiffer");
        let full = CfdOptions { recheck_match: crate::config::RecheckMatch::Full, ..e.opt.clone() };
        let solve = |opt: &CfdOptions| run_all(&RunSetup { opt, ..e.setup() }, &|_| {}).unwrap();
        let checks = |r: &CaseResult| r.warnings.iter().filter(|w| w.starts_with("[IY-F535]") || w.starts_with("[IY-F536]")).count();
        let dir = e.dir.join("work/m0.500_a00.00");
        let out = solve(&full);
        let r = out[0].result.as_ref().unwrap();
        assert!(!r.converged && r.warnings.iter().any(|w| w.starts_with("[IY-F536]")), "{r:?}");
        assert!(dir.join("done_warm.json").exists() && !dir.join("done_cold.json").exists());
        let n0 = e.calls().len();
        // The default judges on CA alone: the stored re-solve becomes the result, and nothing is solved.
        let out = solve(&e.opt);
        assert_eq!(e.calls().len(), n0, "{:?}", e.calls());
        let r = out[0].result.as_ref().unwrap();
        assert!(r.converged && (r.coeffs.cn - 0.003).abs() < 1e-9 && checks(r) == 1, "{r:?}");
        assert!(r.warnings.iter().any(|w| w.starts_with("[IY-F535] the cold start stalled 2.4 orders") && w.contains("so they are not compared")), "{r:?}");
        for f in ["done_cold.json", "history_cold.csv", "history_startup_cold.csv", "case_cold.cfg"] {
            assert!(dir.join(f).exists(), "{f}");
        }
        assert!(!dir.join("done_warm.json").exists() && !dir.join("history_startup.csv").exists());
        assert_eq!(done(&e, &out[0])["converged"], true);
        // Unchanged options: nothing changes.
        let again = solve(&e.opt);
        assert_eq!(e.calls().len(), n0);
        assert_eq!(again[0].result.as_ref().unwrap().warnings, r.warnings);
        // `full` again: the cold result comes back, still without a solve.
        let out = solve(&full);
        assert_eq!(e.calls().len(), n0);
        let r = out[0].result.as_ref().unwrap();
        assert!(!r.converged && r.stalled && r.coeffs.cn.abs() < 1e-9 && checks(r) == 1, "{r:?}");
        assert!(r.warnings.iter().any(|w| w.starts_with("[IY-F536] the cold start stalled 2.4 orders") && w.contains("CN by 1.00 %")), "{r:?}");
        assert!(dir.join("done_warm.json").exists() && dir.join("history_startup.csv").exists() && !dir.join("done_cold.json").exists());
        assert_eq!(done(&e, &out[0])["stalled"], true);
    }

    #[test]
    fn with_recheck_stalls_any_a_warm_stall_is_solved_again_from_its_converged_neighbour() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        // The default: the warm start of alpha 4 (from alpha 0) stays stalled and is not solved again.
        let mut e = env_rans("warm_stall", "warmstall");
        e.opt.machs = vec![0.5];
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[1].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[1].error));
        assert!(r.stalled && !r.converged && !r.warnings.iter().any(|w| w.starts_with("[IY-F53")), "{r:?}");
        assert_eq!(e.calls().len(), 4, "{:?}", e.calls());
        // `any`: alpha 4 is solved again from alpha 8 (of alpha 0 and 8, at the same distance, the larger angle).
        let mut e = env_rans("warm_stall_any", "warmstall");
        e.opt.machs = vec![0.5];
        e.opt.recheck_stalls = crate::config::RecheckStalls::Any;
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[1].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[1].error));
        assert!(r.converged && out[1].warm, "{r:?}");
        assert!(
            r.warnings.iter().any(|w| w.starts_with("[IY-F535] the warm start stalled; solved again from the converged case m0.500_a08.00: converged")),
            "{r:?}"
        );
        let calls = e.calls();
        assert_eq!(calls.len(), 5, "{calls:?}");
        assert_eq!(calls[4], "0.500000 4.000000 history ../m0.500_a08.00/restart.dat");
        // The stalled run is kept under its own names; no restart file is left at the end.
        let dir = out[1].spec.dir(&e.dir.join("work"));
        for f in ["case_stalled.cfg", "su2_stalled.log", "history_stalled.csv", "done_stalled.json"] {
            assert!(dir.join(f).exists(), "{f}");
        }
        let stalled: CaseResult = serde_json::from_str(&std::fs::read_to_string(dir.join("done_stalled.json")).unwrap()).unwrap();
        assert!(stalled.stalled && !stalled.converged, "{stalled:?}");
        assert!(out.iter().all(|o| !o.spec.dir(&e.dir.join("work")).join("restart.dat").exists()));
        assert_converged_means_classified(&out);
        // A later run with `cold` judges the stored re-check again: `cold` does not take the re-solve of a warm start, so the stalled
        // result comes back; `any` takes the re-solve again. Nothing is solved.
        let n0 = e.calls().len();
        let cold = CfdOptions { recheck_stalls: crate::config::RecheckStalls::Cold, ..e.opt.clone() };
        let again = run_all(&RunSetup { opt: &cold, ..e.setup() }, &|_| {}).unwrap();
        let r = again[1].result.as_ref().unwrap();
        assert!(
            r.stalled
                && !r.converged
                && r.warnings.iter().any(|w| w.starts_with("[IY-F536] the warm start stalled; solved again from the converged case m0.500_a08.00")
                    && w.contains("recheck_stalls = \"cold\"")),
            "{r:?}"
        );
        assert!(dir.join("done_warm.json").exists() && !dir.join("done_stalled.json").exists());
        let again = run_all(&e.setup(), &|_| {}).unwrap();
        assert!(again[1].result.as_ref().is_some_and(|r| r.converged && r.warnings.iter().any(|w| w.starts_with("[IY-F535]"))), "{:?}", again[1]);
        assert!(dir.join("done_stalled.json").exists() && !dir.join("done_warm.json").exists());
        assert_eq!(e.calls().len(), n0);
    }

    #[test]
    fn with_recheck_stalls_any_a_warm_stall_of_an_earlier_run_is_solved_again_with_its_neighbour() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let mut e = env_rans("warm_stall_cached", "warmstall");
        e.opt.machs = vec![0.5];
        run_all(&e.setup(), &|_| {}).unwrap();
        let n0 = e.calls().len();
        // The stall was not checked and no restart file is left: alpha 4 and its neighbour alpha 8 are solved again (alpha 4 now
        // from the freestream, as every case whose source has no restart file).
        let any = CfdOptions { recheck_stalls: crate::config::RecheckStalls::Any, ..e.opt.clone() };
        let out = run_all(&RunSetup { opt: &any, ..e.setup() }, &|_| {}).unwrap();
        let calls = e.calls();
        assert!(
            calls[n0..].iter().any(|c| c.starts_with("0.500000 4.000000 ")) && calls[n0..].iter().any(|c| c.starts_with("0.500000 8.000000 ")),
            "{calls:?}"
        );
        assert!(!calls[n0..].iter().any(|c| c.starts_with("0.500000 0.000000 ")), "{calls:?}");
        assert!(out.iter().all(|o| o.result.as_ref().is_some_and(|r| r.converged)), "{out:?}");
    }

    #[test]
    fn rans_cold_two_stage_warm_chain_and_reference_peak() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env_rans("rans_ok", "ok");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        assert!(out.iter().all(|o| o.result.as_ref().is_some_and(|r| r.converged && !r.limit_cycle)), "{out:?}");
        assert_converged_means_classified(&out);
        // Every Mach number starts cold (startup + final stage), the alpha chain is warm.
        let calls = e.calls();
        assert_eq!(calls.iter().filter(|c| c.contains(" history_startup none")).count(), 2, "{calls:?}");
        assert_eq!(calls.iter().filter(|c| c.ends_with(" history restart_startup.dat")).count(), 2, "{calls:?}");
        assert!(calls.contains(&"0.500000 8.000000 history ../m0.500_a04.00/restart.dat".to_string()), "{calls:?}");
        assert_eq!(calls.len(), 2 * 2 + 4);
        assert!(!out[0].warm && out[1].warm && out[2].warm && !out[3].warm);
        // The cold reference peak travels along the warm chain into done.json.
        let peak = ResidualPeak { rho: -1.0, nu: -4.0 };
        for o in &out {
            assert_eq!(o.result.as_ref().unwrap().reference_peak, Some(peak));
            assert!((o.result.as_ref().unwrap().yplus_p95.unwrap() - 1.0).abs() < 1e-12);
        }
        assert_eq!(done(&e, &out[2])["reference_peak"]["rho"], -1.0);
        assert!(done(&e, &out[2]).get("warnings").is_none());
        // Resume: the restart files of finished chains are gone, so a re-run case starts cold.
        let victim = out[2].spec.dir(&e.dir.join("work")).join("done.json");
        std::fs::remove_file(&victim).unwrap();
        let n0 = e.calls().len();
        let again = run_all(&e.setup(), &|_| {}).unwrap();
        assert_eq!(e.calls().len(), n0 + 2);
        assert!(!again[2].warm && again[2].result.as_ref().unwrap().reference_peak == Some(peak));
    }

    /// A RANS run with one mesh per Mach number: the mock SU2 reads a mesh file per Mach number.
    fn per_mach_meshes(e: &Env, hashes: [&str; 2]) -> Vec<MeshRef> {
        [(0.5, hashes[0]), (2.0, hashes[1])]
            .iter()
            .map(|&(m, h)| {
                let file = e.dir.join(format!("mesh-M{m}/mesh.su2"));
                std::fs::create_dir_all(file.parent().unwrap()).unwrap();
                std::fs::write(&file, "x").unwrap();
                MeshRef { mach: Some(m), hash: h.into(), file, previous: None }
            })
            .collect()
    }

    #[test]
    fn every_mach_number_runs_on_its_own_mesh_and_a_changed_mesh_reruns_only_its_cases() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env_rans("rans_meshes", "ok");
        let setup = |hashes: [&str; 2]| RunSetup { meshes: per_mach_meshes(&e, hashes), ..e.setup() };
        let out = run_all(&setup(["h05", "h20"]), &|_| {}).unwrap();
        assert!(out.iter().all(|o| o.result.is_some()), "{out:?}");
        // The SU2 input of a case names the mesh of its Mach number.
        for o in &out {
            let cfg = std::fs::read_to_string(o.spec.dir(&e.dir.join("work")).join("case.cfg")).unwrap();
            let want = e.dir.join(format!("mesh-M{}/mesh.su2", o.spec.mach));
            assert!(cfg.lines().any(|l| l == format!("MESH_FILENAME= {}", want.display())), "{} {cfg}", o.spec.dir_name());
        }
        // The input hash of a case holds the hash of its own mesh: a new mesh of M 0.5 reruns the three cases of M 0.5 only.
        let n0 = e.calls().len();
        let again = run_all(&setup(["h05", "h20"]), &|_| {}).unwrap();
        assert!(again.iter().all(|o| o.cached) && e.calls().len() == n0);
        let changed = run_all(&setup(["h05 remade", "h20"]), &|_| {}).unwrap();
        assert_eq!(changed.iter().map(|o| o.cached).collect::<Vec<_>>(), vec![false, false, false, true, true, true]);
        assert_eq!(e.calls().len(), n0 + 4, "one cold case (startup and final stage) and two warm ones");
    }

    /// The input hash of a case holds the SU2 text of the final stage: the limiter and the flux of a RANS case re-run it, the
    /// key `limiter` of an Euler case (always Venkatakrishnan) does not.
    #[test]
    fn the_limiter_and_the_flux_rerun_the_cases_of_rans_and_the_limiter_key_does_not_rerun_euler() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let solve = |e: &Env, opt: &CfdOptions| run_all(&RunSetup { opt, ..e.setup() }, &|_| {}).unwrap();
        let all = |out: &[CaseOutcome], cached: bool| out.len() == 6 && out.iter().all(|o| o.result.is_some() && o.cached == cached);
        let e = env_rans("rans_limiter_cache", "ok");
        let default = e.opt.clone();
        let spelled = CfdOptions { limiter: Some(Limiter::Venkatakrishnan), ..default.clone() };
        let edge = CfdOptions { limiter: Some(Limiter::VanAlbadaEdge), ..default.clone() };
        let hllc = CfdOptions { scheme: Scheme::Hllc, ..default.clone() };
        assert!(all(&solve(&e, &default), false));
        assert!(all(&solve(&e, &default), true));
        assert!(all(&solve(&e, &spelled), true), "an unset key and \"venkatakrishnan\" are one setting");
        assert!(all(&solve(&e, &edge), false), "another limiter re-solves every case");
        assert!(all(&solve(&e, &edge), true));
        assert!(all(&solve(&e, &hllc), false), "another flux re-solves every case");
        assert!(all(&solve(&e, &hllc), true));
        assert!(all(&solve(&e, &default), false), "and back");
        // Euler: the key changes nothing, another flux re-solves.
        let e = env("euler_limiter_cache", "ok");
        let default = e.opt.clone();
        assert!(all(&solve(&e, &default), false));
        assert!(all(&solve(&e, &CfdOptions { limiter: Some(Limiter::Venkatakrishnan), ..default.clone() }), true));
        assert!(all(&solve(&e, &CfdOptions { scheme: Scheme::Hllc, ..default }), false));
    }

    #[test]
    fn a_restart_file_is_never_read_on_another_mesh() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        // Euler warm-starts alpha = 0 of a Mach number from the previous one. On one shared mesh it does.
        let e = env("meshes_warm", "ok");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        assert!(out[3].warm, "shared mesh: the next Mach number warm-starts");
        // On a mesh of its own it starts cold: the restart file belongs to the mesh it was written on.
        let split = RunSetup { meshes: per_mach_meshes(&e, ["h05", "h20"]), ..e.setup() };
        let out = run_all(&split, &|_| {}).unwrap();
        assert!(out.iter().all(|o| o.result.is_some()));
        assert!(!out[0].warm && out[1].warm && out[2].warm && !out[3].warm && out[4].warm, "{:?}", out.iter().map(|o| o.warm).collect::<Vec<_>>());
    }

    /// The mesh and the SU2 input of the cases of a Mach number are a function of the geometry, the options and that Mach
    /// number: M 1.832 alone and M 1.832 among {1.832, 2.375, 3.147} give the same mesh hash, slot, input text and case hash.
    /// Built the way a run sets itself up (resolved options, a planned mesh per Mach number of `mesh_machs`, `hash_text`).
    #[test]
    fn the_mesh_and_the_su2_input_of_a_mach_number_do_not_depend_on_the_other_mach_numbers_of_the_run() {
        let g = geom::extract(&geom::sample::SampleRocket::default().mesh(), &geom::ExtractOptions::default()).unwrap();
        let atm = AtmosphereModel::default().at(0.0);
        let tools = tools_with(Path::new("none"));
        let spec = CaseSpec::new(1.832, 2.0);
        // (mesh hash, mesh file, SU2 input of the final stage, of the startup stage, case hash) of `spec` in a run of `machs`.
        let run = |machs: &[f64], work: &str| {
            let opt = crate::resolve_options(
                &g,
                &CfdOptions { machs: machs.to_vec(), alphas_deg: vec![0.0, 2.0], alpha_mode: AlphaMode::Single, ..CfdOptions::rans() },
            );
            let work = PathBuf::from(work);
            let plans: Vec<_> = crate::mesh::mesh_machs(&opt).iter().map(|&m| (m, crate::mesh::plan_mesh(&opt, &g, &atm, m, &work, 4))).collect();
            let meshes = plans.iter().map(|(m, p)| MeshRef { mach: Some(*m), hash: p.hash.clone(), file: p.su2(), previous: None }).collect();
            let setup =
                RunSetup { opt: &opt, dims: crate::ref_dims(&g), atm, meshes, work: work.clone(), ranks: 4, parallel: 2, tools: &tools, table_axial: None };
            let mesh = setup.mesh_for(spec.mach).clone();
            let files =
                CaseFiles { mesh: mesh.file.display().to_string(), restart_from: None, stage: Stage::Startup, conservative: false, reduced_turb_cfl: false };
            let startup = su2_config_case(&opt, &spec, &setup.dims, &atm, &files);
            let text = hash_text(&setup, &spec);
            let hash = case_hash(&text, &mesh.hash);
            (mesh.hash, mesh.file, text, startup, hash)
        };
        let alone = run(&[1.832], "/w");
        let three = run(&[1.832, 2.375, 3.147], "/w");
        // The same workdir: everything is equal.
        assert_eq!(alone.0, three.0, "mesh hash");
        assert_eq!(alone.1, three.1, "mesh file");
        assert!(alone.2 == three.2, "SU2 input of the final stage");
        assert!(alone.3 == three.3, "SU2 input of the startup stage");
        assert_eq!(alone.4, three.4, "case hash");
        assert!(alone.1.ends_with("mesh-M1.832/mesh.su2") && alone.2.contains("MACH_NUMBER= 1.832000"), "{:?}", alone.1);
        // Elsewhere, only the paths differ.
        let other = run(&[1.832, 2.375, 3.147], "/elsewhere");
        assert_eq!(alone.0, other.0);
        assert_eq!(alone.2, other.2.replace("/elsewhere", "/w"));
        assert_eq!(alone.3, other.3.replace("/elsewhere", "/w"));
        // The next Mach number in the run has another mesh and another input.
        let m2 = {
            let opt = crate::resolve_options(&g, &CfdOptions { machs: vec![1.832, 2.375, 3.147], ..CfdOptions::rans() });
            crate::mesh::plan_mesh(&opt, &g, &atm, 2.375, Path::new("/w"), 4).hash
        };
        assert_ne!(alone.0, m2);
    }

    #[test]
    fn rans_failed_warm_start_is_solved_cold() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env_rans("rans_warmfail", "warmfail");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        assert!(out.iter().all(|o| o.result.as_ref().is_some_and(|r| r.converged)), "{out:?}");
        // 2 cold cases (2 calls each) + 4 cases with a failed warm attempt and a cold rerun (3 calls each).
        assert_eq!(e.calls().len(), 2 * 2 + 4 * 3, "{:?}", e.calls());
        let r = out[1].result.as_ref().unwrap();
        assert!(!out[1].warm && r.warnings.iter().any(|w| w.contains("warm start failed") && w.contains("freestream")), "{r:?}");
    }

    /// The RANS mock behind a launcher that notes, for every SU2 start, the restart file the stage writes, the
    /// `REF_DIMENSIONALIZATION` of its input and the formulation recorded for that restart file at that moment
    /// (`records`), and that can swap the record of the startup restart before the first second-order stage (`swap`).
    fn env_rans_recording(name: &str, mode: &str, nondimensional: bool) -> Env {
        let mut e = env_rans(name, mode);
        e.opt.nondimensional = Some(nondimensional);
        let script = e.dir.join("su2_recording.sh");
        std::fs::write(
            &script,
            r#"#!/bin/sh
cfg=$1
d=$(dirname "$0")
rf=$(grep '^RESTART_FILENAME' $cfg | cut -d' ' -f2)
ref=$(grep '^REF_DIMENSIONALIZATION' $cfg | cut -d' ' -f2)
echo "$rf $ref $(cat $rf.formulation 2>/dev/null || echo none)" >> "$d/records"
if [ -f "$d/swap" ] && [ "$rf" = restart.dat ] && [ ! -f swapped ]; then cp "$d/swap" restart_startup.dat.formulation; touch swapped; fi
exec "$d/su2_mock_rans.sh" "$@"
"#,
        )
        .unwrap();
        std::fs::set_permissions(&script, std::fs::Permissions::from_mode(0o755)).unwrap();
        e.tools = tools_with(&script);
        e
    }

    fn records(e: &Env) -> Vec<String> {
        std::fs::read_to_string(e.dir.join("records")).unwrap_or_default().lines().map(str::to_string).collect()
    }

    /// The case M 0.5, alpha 4 offered the restart file of its alpha 0 neighbour, which carries `record` (`None`: no record).
    /// Returns the SU2 calls, the outcome and the record of the case's own restart file.
    fn offered_restart(name: &str, nondimensional: bool, record: Option<&str>) -> (Vec<String>, CaseOutcome, Option<String>) {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env_rans_recording(name, "ok", nondimensional);
        let work = e.dir.join("work");
        let neighbour = work.join("m0.500_a00.00");
        std::fs::create_dir_all(&neighbour).unwrap();
        std::fs::write(neighbour.join("restart.dat"), "Density Nu_Tilde restart").unwrap();
        if let Some(r) = record {
            std::fs::write(neighbour.join("restart.dat.formulation"), format!("{r}\n")).unwrap();
        }
        let spec = CaseSpec::new(0.5, 4.0);
        std::fs::create_dir_all(spec.dir(&work)).unwrap();
        let warm = WarmStart { restart: neighbour.join("restart.dat"), reference: Some(ResidualPeak { rho: -1.0, nu: -4.0 }), peaks: Reference::default() };
        let (tx, _rx) = mpsc::channel();
        let out = run_rans_case(&e.setup(), 1, spec, "h", Some(warm), true, &tx).unwrap();
        let own = crate::formulation::read_record(&spec.dir(&work).join("restart.dat"));
        (e.calls(), out, own)
    }

    #[test]
    fn a_restart_file_of_the_other_formulation_never_seeds_a_case() {
        const SI: &str = "DIMENSIONAL";
        const ND: &str = "FREESTREAM_PRESS_EQ_ONE";
        let warm = |calls: &[String]| calls == ["0.500000 4.000000 history ../m0.500_a00.00/restart.dat"];
        let cold = |calls: &[String]| calls == ["0.500000 4.000000 history_startup none", "0.500000 4.000000 history restart_startup.dat"];
        let f532 = |o: &CaseOutcome| {
            let r = o.result.as_ref().expect("the case finished");
            r.warnings.iter().filter(|w| w.starts_with("[IY-F532] the warm start was not used") && w.ends_with("solved again from the freestream")).count()
        };
        // Same formulation, both ways: the warm start is used, nothing is reported, and the case records its own formulation.
        let (calls, out, own) = offered_restart("formulation_si_si", false, Some(SI));
        assert!(warm(&calls) && out.warm && f532(&out) == 0, "{calls:?}");
        assert_eq!(own.as_deref(), Some(SI));
        let (calls, out, own) = offered_restart("formulation_nd_nd", true, Some(ND));
        assert!(warm(&calls) && out.warm && f532(&out) == 0, "{calls:?}");
        assert_eq!(own.as_deref(), Some(ND));
        // A restart file without a record is dimensional: a default run reads it ...
        let (calls, out, own) = offered_restart("formulation_si_none", false, None);
        assert!(warm(&calls) && out.warm && f532(&out) == 0, "{calls:?}");
        assert_eq!(own.as_deref(), Some(SI));
        // ... and a non-dimensional run solves from the freestream, with the warning and with its own records in order.
        let (calls, out, own) = offered_restart("formulation_nd_none", true, None);
        assert!(cold(&calls) && !out.warm && f532(&out) == 1, "{calls:?}");
        assert!(out.result.as_ref().unwrap().warnings.iter().any(|w| w.contains("no record") && w.contains(ND)), "{:?}", out.result);
        assert_eq!(own.as_deref(), Some(ND));
        // The other formulation, both directions: solved from the freestream, with the warning naming both.
        let (calls, out, own) = offered_restart("formulation_si_nd", false, Some(ND));
        assert!(cold(&calls) && !out.warm && f532(&out) == 1, "{calls:?}");
        assert!(out.result.as_ref().unwrap().warnings.iter().any(|w| w.contains("written with REF_DIMENSIONALIZATION FREESTREAM_PRESS_EQ_ONE")));
        assert_eq!(own.as_deref(), Some(SI));
        let (calls, out, own) = offered_restart("formulation_nd_si", true, Some(SI));
        assert!(cold(&calls) && !out.warm && f532(&out) == 1, "{calls:?}");
        assert!(out.result.as_ref().unwrap().warnings.iter().any(|w| w.contains("written with REF_DIMENSIONALIZATION DIMENSIONAL")));
        assert_eq!(own.as_deref(), Some(ND));
        // A rejected warm start is the same outcome as one that failed: the case is converged, cold, with the cold reference.
        assert!(out.result.as_ref().unwrap().converged && out.result.as_ref().unwrap().reference_peak == Some(ResidualPeak { rho: -1.0, nu: -4.0 }));
    }

    #[test]
    fn the_record_is_written_before_each_stage_starts_and_names_the_formulation_of_its_input() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        for (nondimensional, name) in [(false, "DIMENSIONAL"), (true, "FREESTREAM_PRESS_EQ_ONE")] {
            // A first attempt of the second-order stage that diverges and the conservative retry of it: every start has its record.
            let mut e = env_rans_recording(&format!("formulation_records_{name}"), "diverge", nondimensional);
            e.opt.machs = vec![0.5];
            e.opt.alphas_deg = vec![0.0, 4.0];
            let out = run_all(&e.setup(), &|_| {}).unwrap();
            assert!(out.iter().all(|o| o.result.is_some()), "{out:?}");
            // The cold case: the startup, the diverging stage and its conservative retry; then the warm case: its stage. The record
            // of the restart file the stage writes is there when SU2 starts, and names the formulation of the SU2 input.
            let want: Vec<String> = ["restart_startup.dat", "restart.dat", "restart.dat", "restart.dat"].iter().map(|f| format!("{f} {name} {name}")).collect();
            assert_eq!(records(&e), want);
            // Restart files are removed with their records once nothing needs them.
            let dir = out[0].spec.dir(&e.dir.join("work"));
            for f in ["restart.dat", "restart_startup.dat"] {
                assert!(!dir.join(f).exists() && !dir.join(format!("{f}.formulation")).exists(), "{f}");
            }
        }
    }

    #[test]
    fn a_startup_restart_of_the_other_formulation_restarts_the_startup() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        // The second-order stage diverges and is repeated from the startup result; the record of that result is not the case's.
        for (nondimensional, other) in [(false, "FREESTREAM_PRESS_EQ_ONE"), (true, "DIMENSIONAL")] {
            let mut e = env_rans_recording(&format!("formulation_startup_{other}"), "diverge", nondimensional);
            e.opt.machs = vec![0.5];
            e.opt.alphas_deg = vec![0.0];
            std::fs::write(e.dir.join("swap"), format!("{other}\n")).unwrap();
            let out = run_all(&e.setup(), &|_| {}).unwrap();
            let r = out[0].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[0].error));
            assert!(r.converged && !out[0].warm, "{r:?}");
            let calls = e.calls();
            // startup, diverging stage; then the startup again (not the stored one), then the stage from it.
            assert_eq!(
                calls,
                ["0.500000 0.000000 history_startup none", "0.500000 0.000000 history restart_startup.dat"]
                    .iter()
                    .chain(["0.500000 0.000000 history_startup none", "0.500000 0.000000 history restart_startup.dat"].iter())
                    .map(|s| s.to_string())
                    .collect::<Vec<_>>(),
                "{calls:?}"
            );
            let n = r
                .warnings
                .iter()
                .filter(|w| w.starts_with("[IY-F532] the first-order startup restart was not used") && w.ends_with("the startup is run again"))
                .count();
            assert_eq!(n, 1, "{:?}", r.warnings);
            assert!(r.warnings.iter().any(|w| w.contains("[IY-F527]")), "the divergence retry is still reported: {:?}", r.warnings);
        }
    }

    #[test]
    fn a_record_of_an_earlier_run_does_not_outlive_the_start_of_the_case() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        // The startup always diverges, so the case fails before the second-order stage would have written its own record: a
        // record that was in the directory when the case started is still there at the end unless the start removed it.
        let e = env_rans("formulation_clear", "sdiverge2");
        let spec = CaseSpec::new(0.5, 0.0);
        let dir = spec.dir(&e.dir.join("work"));
        std::fs::create_dir_all(&dir).unwrap();
        let stale = dir.join("restart.dat.formulation");
        std::fs::write(&stale, "FREESTREAM_PRESS_EQ_ONE\n").unwrap();
        let (tx, _rx) = mpsc::channel();
        let out = run_case(&e.setup(), 0, spec, "h", None, &tx).unwrap();
        assert!(out.result.is_none() && out.error.as_deref().is_some_and(|m| m.contains("startup diverged twice")), "{out:?}");
        assert!(!stale.exists() && !dir.join("restart.dat").exists());
    }

    #[test]
    fn a_diverged_second_order_stage_leaves_neither_a_restart_file_nor_its_record() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        // Both attempts diverge: the runner removes the restart file of each, and its record with it (the retry writes a new
        // record before it starts, so a record left by the first removal would still be there at the end).
        let e = env_rans("formulation_diverged", "diverge2");
        let spec = CaseSpec::new(0.5, 0.0);
        let dir = spec.dir(&e.dir.join("work"));
        std::fs::create_dir_all(&dir).unwrap();
        let (tx, _rx) = mpsc::channel();
        let out = run_rans_case(&e.setup(), 0, spec, "h", None, true, &tx).unwrap();
        assert!(out.result.is_none() && out.error.as_deref().is_some_and(|m| m.contains("diverged twice")), "{out:?}");
        for f in ["restart.dat", "restart.dat.formulation"] {
            assert!(!dir.join(f).exists(), "{f}");
        }
    }

    #[test]
    fn a_done_json_of_the_other_formulation_is_not_accepted_on_resume() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        // The input hash holds the SU2 text, which names the formulation.
        let e = env_rans("formulation_hash", "ok");
        let spec = CaseSpec::new(0.5, 4.0);
        let si = CfdOptions { nondimensional: Some(false), ..e.opt.clone() };
        let nd = CfdOptions { nondimensional: Some(true), ..e.opt.clone() };
        let hash = |o: &CfdOptions| {
            let setup = RunSetup { opt: o, ..e.setup() };
            let text = hash_text(&setup, &spec);
            (case_hash(&text, &setup.mesh_for(0.5).hash), text)
        };
        let ((h_si, t_si), (h_nd, t_nd)) = (hash(&si), hash(&nd));
        assert!(t_si.contains("REF_DIMENSIONALIZATION= DIMENSIONAL") && t_nd.contains("REF_DIMENSIONALIZATION= FREESTREAM_PRESS_EQ_ONE"));
        assert_ne!(h_si, h_nd);
        // The key left out is the non-dimensional formulation of a RANS run with Roe or HLLC (SI units with `scheme = "jst"`).
        assert_eq!(h_nd, hash(&e.opt).0);
        assert_eq!(h_si, hash(&CfdOptions { nondimensional: Some(false), ..e.opt.clone() }).0);
        let jst = |key| CfdOptions { scheme: Scheme::Jst, nondimensional: key, ..e.opt.clone() };
        assert_eq!(hash(&jst(None)).0, hash(&jst(Some(false))).0);
        // A stored result of one formulation is read back by that formulation only.
        let dir = e.dir.join("stored");
        let result = |h: &str| -> CaseResult {
            serde_json::from_value(serde_json::json!({
                "input_hash": h, "mach": 0.5, "alpha_deg": 4.0, "coeffs": {"cn": 0.2, "ca": 0.3, "mom": 0.0},
                "iterations": 10, "converged": true, "residual_first": null, "residual_last": null, "wall_seconds": 1.0
            }))
            .unwrap()
        };
        write_done(&dir, &result(&h_si)).unwrap();
        assert!(read_done(&dir, &h_si).is_some() && read_done(&dir, &h_nd).is_none());
        write_done(&dir, &result(&h_nd)).unwrap();
        assert!(read_done(&dir, &h_nd).is_some() && read_done(&dir, &h_si).is_none());
    }

    #[test]
    fn switching_the_formulation_re_solves_every_case_and_the_chains_stay_warm() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env_rans("formulation_resume", "ok");
        let solve = |nondimensional: bool| {
            let opt = CfdOptions { nondimensional: Some(nondimensional), ..e.opt.clone() };
            run_all(&RunSetup { opt: &opt, ..e.setup() }, &|_| {}).unwrap()
        };
        let all = |out: &[CaseOutcome], cached: bool| out.len() == 6 && out.iter().all(|o| o.result.is_some() && o.cached == cached);
        let first = solve(false);
        assert!(all(&first, false));
        assert!(all(&solve(false), true), "an unchanged run is a no-op");
        // The other formulation: nothing is taken from the done.json files of the first run, the cases are solved again, and the
        // alpha chain of each Mach number is warm (the records written by the run itself never reject its own restart files).
        let nd = solve(true);
        assert!(all(&nd, false));
        assert!(!nd[0].warm && nd[1].warm && nd[2].warm && !nd[3].warm && nd[4].warm && nd[5].warm);
        assert!(nd.iter().all(|o| o.result.as_ref().unwrap().warnings.iter().all(|w| !w.contains("IY-F532"))));
        assert!(all(&solve(true), true));
        // And back.
        let back = solve(false);
        assert!(all(&back, false));
        assert!(back[1].warm && back[2].warm && back[4].warm && back[5].warm);
        // No restart file or record is left behind by finished chains.
        for o in &back {
            let dir = o.spec.dir(&e.dir.join("work"));
            assert!(["restart.dat", "restart_startup.dat"].iter().all(|f| !dir.join(f).exists() && !dir.join(format!("{f}.formulation")).exists()));
        }
    }

    #[test]
    fn rans_limit_cycle_is_accepted_unconverged_and_thick_wall_warns() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env_rans("rans_cycle", "cycle");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        assert_converged_means_classified(&out);
        // The cold alpha = 0 cases cycle; the warm ones converge.
        let r0 = out[0].result.as_ref().expect("limit cycle accepted");
        assert!(!r0.converged && r0.limit_cycle && r0.warnings.iter().any(|w| w.contains("limit cycle")), "{r0:?}");
        assert!((r0.coeffs.ca - 0.301).abs() < 1e-3, "window average {}", r0.coeffs.ca);
        assert!(out[1].result.as_ref().unwrap().converged);
        write_cases_csv(&e.dir.join("cases.csv"), &out, &[], AlphaMode::Single).unwrap();
        let csv = std::fs::read_to_string(e.dir.join("cases.csv")).unwrap();
        assert_eq!(csv.lines().filter(|l| l.contains(",unconverged,")).count(), 2, "{csv}");
        // RANS columns: residual_first is the first row of the second-order history (cold: -2.0), the reference is
        // the startup peak (-1.0), then the drop and the verdict.
        let head: Vec<&str> = csv.lines().next().unwrap().split(',').collect();
        let row: Vec<&str> = csv.lines().nth(1).unwrap().split(',').collect();
        let col = |name: &str| row[head.iter().position(|h| *h == name).unwrap()];
        assert_eq!(head.len(), row.len());
        assert_eq!((col("residual_first"), col("residual_reference"), col("rans_verdict")), ("-2.00000000e0", "-1.00000000e0", "limit_cycle"), "{csv}");
        assert!(col("residual_drop").parse::<f64>().unwrap() > 2.0, "{csv}");
        let row2: Vec<&str> = csv.lines().nth(2).unwrap().split(',').collect();
        assert_eq!(row2[head.iter().position(|h| *h == "rans_verdict").unwrap()], "converged");
        // The classification columns: every RANS case has one, and a converged one is not a stall.
        assert!(["converged", "unfinished", "stalled", "limit_cycle"].contains(&col("convergence")), "{csv}");
        assert_eq!(row2[head.iter().position(|h| *h == "convergence").unwrap()], "converged", "{csv}");
        let e = env_rans("rans_thick", "thick");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[0].result.as_ref().unwrap();
        assert!(r.converged && (r.yplus_p95.unwrap() - 4.0).abs() < 1e-12);
        assert!(r.warnings.iter().any(|w| w.contains("y+ P95 = 4.00 exceeds 3")), "{r:?}");
        assert!(done(&e, &out[0])["warnings"][0].as_str().unwrap().contains("y+"));
    }

    #[test]
    fn a_rans_case_the_acceptance_rule_rejects_is_kept_at_the_end_of_the_run_with_its_classification() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        // The density of the cold cases falls 1.6 orders only and is still falling: the verdict is `Rejected`, the
        // classification `unfinished`. The case is kept, accepted and not converged; its warm successors converge.
        let e = env_rans("rans_weak", "weak");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        assert!(out.iter().all(|o| o.result.is_some()), "{:?}", out.iter().map(|o| o.error.clone()).collect::<Vec<_>>());
        let r = out[0].result.as_ref().unwrap();
        assert!(!r.converged && !r.limit_cycle && !r.stalled, "{r:?}");
        assert_eq!(r.convergence.status, Status::Unfinished, "{}", r.convergence.reason);
        assert!(r.warnings.iter().any(|w| w.starts_with("[IY-F529]") && w.contains("classified unfinished")), "{r:?}");
        assert!(out[1].result.as_ref().unwrap().converged && out[1].warm);
        assert_converged_means_classified(&out);
        write_cases_csv(&e.dir.join("cases.csv"), &out, &[], AlphaMode::Single).unwrap();
        let csv = std::fs::read_to_string(e.dir.join("cases.csv")).unwrap();
        let head: Vec<&str> = csv.lines().next().unwrap().split(',').collect();
        let col = |row: usize, name: &str| csv.lines().nth(row).unwrap().split(',').nth(head.iter().position(|h| *h == name).unwrap()).unwrap().to_string();
        assert_eq!(
            (col(1, "status").as_str(), col(1, "rans_verdict").as_str(), col(1, "convergence").as_str()),
            ("accepted", "not_converged", "unfinished"),
            "{csv}"
        );
        assert_eq!((col(2, "status").as_str(), col(2, "rans_verdict").as_str()), ("converged", "converged"));
        // The quality map takes the status of the kept case.
        assert_eq!(crate::quality::raw_cases(&out)[0].status, aero::quality::Convergence::Unfinished);
    }

    #[test]
    fn a_rans_case_classified_diverged_is_never_kept_whichever_verdict_ended_it() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        // The forces of the cold cases oscillate (verdict `LimitCycle`) or the density stalls (`Stalled`) while the SA residual
        // climbs back over the peak of the cold start, 2.4 orders above its minimum: short of the 3 orders that end a run as
        // diverged, so the runner sees nothing, and the classification is `diverged`.
        for (mode, verdict) in [("cycle_div", "limit cycle"), ("stall_div", "stall")] {
            let mut e = env_rans(&format!("rans_{mode}"), mode);
            e.opt.machs = vec![0.5];
            e.opt.alphas_deg = vec![0.0, 4.0];
            let out = run_all(&e.setup(), &|_| {}).unwrap();
            assert!(out.iter().all(|o| o.result.is_none()), "{mode}: {:?}", out.iter().map(|o| o.result.is_some()).collect::<Vec<_>>());
            for o in &out {
                let msg = o.error.as_ref().unwrap();
                assert!(msg.starts_with("[IY-F119] not converged (SU2 convergence stop)") && msg.contains("classified diverged"), "{mode}: {msg}");
                assert!(!done_path(&e, o).exists(), "{mode}: a failed case has no done.json");
                let rec = crate::case::read_failed(&o.spec.dir(&e.dir.join("work"))).unwrap();
                assert_eq!(rec.convergence.status, Status::Diverged, "{mode}: {}", rec.convergence.reason);
            }
            // The verdict the runner reached on the history was what the mode says: the case would have been accepted before.
            let dir = out[0].spec.dir(&e.dir.join("work"));
            let h = History::read(&dir.join("history.csv")).unwrap();
            let v = rans_verdict(&h, ResidualPeak { rho: -1.0, nu: -4.0 }, 10, StabilityKind::Pitch, length_ratio(&e.setup(), 0.5));
            assert!(
                h.rans_divergence().is_none() && matches!((verdict, &v), ("limit cycle", RansVerdict::LimitCycle) | ("stall", RansVerdict::Stalled(_))),
                "{mode}: {v:?}"
            );
            let raw = crate::quality::raw_cases(&out);
            assert!(raw.iter().all(|c| !c.has_result && c.status == aero::quality::Convergence::Diverged), "{mode}: {raw:?}");
        }
    }

    #[test]
    fn a_warm_start_whose_history_is_classified_diverged_is_solved_again_cold() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let mut e = env_rans("rans_warmdiv", "warmdiv");
        e.opt.machs = vec![0.5];
        e.opt.alphas_deg = vec![0.0, 4.0];
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        // alpha = 0 is cold and converges; alpha = 4 starts from it, is classified diverged (a limit cycle by verdict), and is solved
        // again from the freestream, where it converges.
        let r = out[1].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[1].error));
        assert!(r.converged && !out[1].warm, "{r:?}");
        assert!(r.warnings.iter().any(|w| w.starts_with("[IY-F525]") && w.contains("classified diverged")), "{:?}", r.warnings);
        assert_eq!(e.calls().len(), 2 + 1 + 2, "{:?}", e.calls());
        assert_converged_means_classified(&out);
    }

    /// The input of every SU2 start of the RANS mock, in the order the runner made them: the header the mock wrote
    /// ("mach aoa conv solution") and the lines of the input.
    fn su2_inputs(e: &Env) -> Vec<(String, Vec<String>)> {
        let mut out: Vec<(String, Vec<String>)> = Vec::new();
        for l in std::fs::read_to_string(e.dir.join("cfgs")).unwrap_or_default().lines() {
            match l.strip_prefix("== ") {
                Some(head) => out.push((head.to_string(), Vec::new())),
                None => out.last_mut().expect("the log starts with a header").1.push(l.to_string()),
            }
        }
        out
    }

    /// The inputs of the SU2 starts whose header is `head`.
    fn inputs_of<'a>(all: &'a [(String, Vec<String>)], head: &str) -> Vec<&'a Vec<String>> {
        all.iter().filter(|(h, _)| h == head).map(|(_, lines)| lines).collect()
    }

    /// `lines` of an input with the line of the warm retry directly after the CFL limits.
    fn with_the_sa_cfl_line(lines: &[String]) -> Vec<String> {
        let at = lines.iter().position(|l| l.starts_with("CFL_ADAPT_PARAM=")).expect("the input has CFL_ADAPT_PARAM");
        let mut v = lines.to_vec();
        v.insert(at + 1, "CFL_REDUCTION_TURB= 0.2".into());
        v
    }

    /// Every SU2 start of the RANS mock: "mach aoa conv cons=0|1", with " at=1" for the second-order stage with the normal CFL limit
    /// that sets the CFL of the SA equation.
    fn su2_stages(e: &Env) -> Vec<String> {
        std::fs::read_to_string(e.dir.join("stages")).unwrap_or_default().lines().map(str::to_string).collect()
    }

    /// The text of the warning of a warm start that diverged and was run again, with the reason the mock's kill gives.
    fn warm_retry_warning(reason: &str) -> String {
        format!("[IY-F551] the warm start diverged ({reason}); solved again from the same restart with the CFL of the SA equation at 0.2 of the flow CFL")
    }

    /// The position of the first warning that starts with `prefix`.
    fn warning_index(warnings: &[String], prefix: &str) -> Option<usize> {
        warnings.iter().position(|w| w.starts_with(prefix))
    }

    /// The warm start of alpha 4 has the SA residual climb until the divergence rule kills it (`warmsa`; it does not climb when the
    /// input has the CFL of the SA equation at 0.2 of the flow CFL). The case is run once more from the same restart with that line
    /// and nothing else changed, converges, and is not solved from the freestream.
    #[test]
    fn a_warm_start_killed_by_a_rise_of_the_sa_residual_is_run_again_from_the_same_restart_with_the_sa_cfl_reduced() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let mut e = env_rans("rans_warmsa", "warmsa");
        e.opt.machs = vec![0.5];
        e.opt.alphas_deg = vec![0.0, 4.0];
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[1].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[1].error));
        assert!(r.converged && r.convergence.status == Status::Converged && out[1].warm, "{r:?}");
        assert_converged_means_classified(&out);
        // The warning names the reason of the first kill; the freestream is not used.
        assert_eq!(r.warnings, [warm_retry_warning("the SA residual rose 6.8 orders above its minimum (-8.50 -> -1.70)")]);
        assert_eq!(done(&e, &out[1])["warnings"][0], r.warnings[0].as_str());
        // alpha 0 cold (startup and second-order stage), alpha 4 twice from the restart of alpha 0, no startup of alpha 4.
        let restart = "../m0.500_a00.00/restart.dat";
        assert_eq!(
            e.calls(),
            [
                "0.500000 0.000000 history_startup none".to_string(),
                "0.500000 0.000000 history restart_startup.dat".to_string(),
                format!("0.500000 4.000000 history {restart}"),
                format!("0.500000 4.000000 history {restart}"),
            ]
        );
        let stages: Vec<String> = su2_stages(&e).into_iter().filter(|s| s.starts_with("0.500000 4.000000")).collect();
        assert_eq!(stages, ["0.500000 4.000000 history cons=0", "0.500000 4.000000 history cons=0 at=1"]);
        // The input of the retry is the input of the first attempt and the CFL of the SA equation after the CFL limits: the same
        // restart, the same flux, limiter and CFL limit.
        let all = su2_inputs(&e);
        let both = inputs_of(&all, &format!("0.500000 4.000000 history {restart}"));
        assert_eq!(both.len(), 2);
        assert!(!both[0].iter().any(|l| l.starts_with("CFL_REDUCTION_TURB=")));
        assert_eq!(*both[1], with_the_sa_cfl_line(both[0]));
        assert!(both[1].iter().any(|l| l == &format!("SOLUTION_FILENAME= {restart}")));
        assert!(both[1].windows(2).any(|w| w[0] == "CFL_ADAPT_PARAM= ( 0.5, 1.2, 1.000, 200.0 )" && w[1] == "CFL_REDUCTION_TURB= 0.2"));
    }

    /// The retry is killed as well (`warmsa2`): the case goes on as it did before the retry existed, from the freestream, with the
    /// reasons of both kills in the warnings, and the warm start is not run a third time.
    #[test]
    fn a_warm_start_whose_retry_with_the_sa_cfl_reduced_is_killed_too_is_solved_from_the_freestream() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let mut e = env_rans("rans_warmsa2", "warmsa2");
        e.opt.machs = vec![0.5];
        e.opt.alphas_deg = vec![0.0, 4.0];
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[1].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[1].error));
        assert!(r.converged && r.convergence.status == Status::Converged && !out[1].warm, "{r:?}");
        // IY-F551 with the first reason, then IY-F525 with the second (the retry climbs by 8.5 orders, the first attempt by 6.8).
        assert_eq!(
            r.warnings,
            [
                warm_retry_warning("the SA residual rose 6.8 orders above its minimum (-8.50 -> -1.70)"),
                "[IY-F525] the warm start failed (diverged: the SA residual rose 8.5 orders above its minimum (-8.50 -> 0.00)); solved again from the freestream"
                    .to_string(),
            ]
        );
        // Two warm starts of alpha 4 (the first attempt and one retry), then the startup and the second-order stage from the freestream.
        let restart = "../m0.500_a00.00/restart.dat";
        let calls = e.calls();
        assert_eq!(calls.iter().filter(|c| c.starts_with("0.500000 4.000000") && c.ends_with(restart)).count(), 2, "{calls:?}");
        assert_eq!(
            calls[2..],
            [
                format!("0.500000 4.000000 history {restart}"),
                format!("0.500000 4.000000 history {restart}"),
                "0.500000 4.000000 history_startup none".to_string(),
                "0.500000 4.000000 history restart_startup.dat".to_string(),
            ]
        );
        // Only the retry has the line; the second-order stage from the freestream does not.
        let stages: Vec<String> = su2_stages(&e).into_iter().filter(|s| s.starts_with("0.500000 4.000000")).collect();
        assert_eq!(
            stages,
            [
                "0.500000 4.000000 history cons=0",
                "0.500000 4.000000 history cons=0 at=1",
                "0.500000 4.000000 history_startup cons=0",
                "0.500000 4.000000 history cons=0"
            ]
        );
    }

    /// The re-solve of a cold stall is killed (`coldstall_sa`), the retry with the CFL of the SA equation at 0.2 of the flow CFL
    /// from the same restart converges and agrees: it is the result of the case (IY-F535) and says it was run again.
    #[test]
    fn a_re_solve_killed_by_a_rise_of_the_sa_residual_is_run_again_with_the_sa_cfl_reduced_and_becomes_the_result() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env_cold("cold_resolve_sa", "coldstall_sa");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[0].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[0].error));
        assert!(r.converged && r.convergence.status == Status::Converged && out[0].warm && !r.stalled, "{r:?}");
        assert_converged_means_classified(&out);
        assert_eq!(r.warnings.len(), 2, "{:?}", r.warnings);
        assert_eq!(r.warnings[0], warm_retry_warning("the SA residual rose 6.8 orders above its minimum (-5.00 -> 1.80)"));
        assert!(
            r.warnings[1].starts_with("[IY-F535] the cold start stalled 2.4 orders below the peak of its startup")
                && r.warnings[1].contains("solved again from the converged case m0.500_a04.00: converged;"),
            "{:?}",
            r.warnings
        );
        assert_eq!(done(&e, &out[0])["warnings"].as_array().unwrap().len(), 2);
        // alpha 0 cold, alpha 4 from it, then the re-solve of alpha 0 from alpha 4 twice.
        let restart = "../m0.500_a04.00/restart.dat";
        let calls = e.calls();
        assert_eq!(calls.len(), 5, "{calls:?}");
        assert_eq!(calls[3..], [format!("0.500000 0.000000 history {restart}"), format!("0.500000 0.000000 history {restart}")]);
        let stages: Vec<String> = su2_stages(&e).into_iter().filter(|s| s.starts_with("0.500000 0.000000")).collect();
        assert_eq!(
            stages,
            [
                "0.500000 0.000000 history_startup cons=0",
                "0.500000 0.000000 history cons=0",
                "0.500000 0.000000 history cons=0",
                "0.500000 0.000000 history cons=0 at=1"
            ]
        );
        let all = su2_inputs(&e);
        let both = inputs_of(&all, &format!("0.500000 0.000000 history {restart}"));
        assert_eq!(both.len(), 2);
        assert_eq!(*both[1], with_the_sa_cfl_line(both[0]));
        // The cold run is kept under its own names, as after any re-check.
        let dir = out[0].spec.dir(&e.dir.join("work"));
        assert!(dir.join("done_cold.json").exists() && !dir.join("done_warm.json").exists());
    }

    /// The re-solve and its retry are both killed (`coldstall_sa2`): the cold result is kept, IY-F536 names the second kill, and the
    /// record says that the re-solve was run again. The re-solve is not run a third time.
    #[test]
    fn a_re_solve_whose_retry_with_the_sa_cfl_reduced_is_killed_too_leaves_the_cold_result_and_says_both() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env_cold("cold_resolve_sa2", "coldstall_sa2");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[0].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[0].error));
        assert!(!r.converged && r.stalled && !out[0].warm, "{r:?}");
        let (f520, f551, f536) = (warning_index(&r.warnings, "[IY-F520]"), warning_index(&r.warnings, "[IY-F551]"), warning_index(&r.warnings, "[IY-F536]"));
        assert!(f520 < f551 && f551 < f536 && f520.is_some(), "{:?}", r.warnings);
        assert_eq!(r.warnings.len(), 3, "{:?}", r.warnings);
        assert_eq!(r.warnings[1], warm_retry_warning("the SA residual rose 6.8 orders above its minimum (-5.00 -> 1.80)"));
        assert_eq!(
            r.warnings[2],
            "[IY-F536] the cold start stalled 2.4 orders below the peak of its startup (a converged case needs 3); solved again from the converged case \
             m0.500_a04.00: the re-solve failed: diverged: the SA residual rose 8.5 orders above its minimum (-5.00 -> 3.50); the cold result is kept"
        );
        assert_eq!(done(&e, &out[0])["warnings"].as_array().unwrap().len(), 3);
        // alpha 0 cold (startup and second-order stage), alpha 4 from it, and the re-solve of alpha 0 from alpha 4 twice: no more.
        let restart = "../m0.500_a04.00/restart.dat";
        let calls = e.calls();
        assert_eq!(calls.len(), 5, "{calls:?}");
        assert_eq!(calls.iter().filter(|c| c.starts_with("0.500000 0.000000") && c.ends_with(restart)).count(), 2, "{calls:?}");
        // The files of the last attempt are kept for the record, the cold ones are back under their names.
        let dir = out[0].spec.dir(&e.dir.join("work"));
        for f in ["case_warm.cfg", "su2_warm.log", "history_warm.csv", "history.csv", "history_startup.csv"] {
            assert!(dir.join(f).exists(), "{f}");
        }
        assert!(!dir.join("done_cold.json").exists());
        let kept = std::fs::read_to_string(dir.join("case_warm.cfg")).unwrap();
        assert!(kept.contains("CFL_REDUCTION_TURB= 0.2"), "{kept}");
        assert!(!dir.join("restart.dat").exists());
    }

    /// The retry of the re-solve converges, but its coefficients differ from the cold result (`coldstall_sadiffer`): the cold result
    /// is kept (IY-F536 with the differences) and the record says the re-solve was run again.
    #[test]
    fn a_retried_re_solve_whose_coefficients_differ_leaves_the_cold_result_and_says_it_was_run_again() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env_cold("cold_resolve_sadiffer", "coldstall_sadiffer");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[0].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[0].error));
        assert!(!r.converged && r.stalled && !out[0].warm, "{r:?}");
        let (f520, f551, f536) = (warning_index(&r.warnings, "[IY-F520]"), warning_index(&r.warnings, "[IY-F551]"), warning_index(&r.warnings, "[IY-F536]"));
        assert!(f520 < f551 && f551 < f536 && f520.is_some(), "{:?}", r.warnings);
        assert_eq!(r.warnings.len(), 3, "{:?}", r.warnings);
        assert_eq!(r.warnings[1], warm_retry_warning("the SA residual rose 6.8 orders above its minimum (-5.00 -> 1.80)"));
        assert!(r.warnings[2].contains("the re-solve converged, but CA differs by 3.33 % of the force scale"), "{:?}", r.warnings);
        assert_eq!(e.calls().len(), 5, "{:?}", e.calls());
        // The converged retry is kept for the record.
        let dir = out[0].spec.dir(&e.dir.join("work"));
        assert!(dir.join("done_warm.json").exists() && !dir.join("done_cold.json").exists());
        let warm: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(dir.join("done_warm.json")).unwrap()).unwrap();
        assert_eq!(warm["warnings"][0], warm_retry_warning("the SA residual rose 6.8 orders above its minimum (-5.00 -> 1.80)").as_str());
    }

    /// A cold second-order stage that diverges is repeated with the CFL limit capped at 20 and never with the CFL of the SA equation
    /// of the warm retry alone: the only second-order stage with that line is the conservative one, which sets it itself.
    #[test]
    fn a_diverged_cold_second_order_stage_is_repeated_conservatively_and_never_with_the_sa_cfl_of_the_warm_retry() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        for mode in ["diverge", "diverge2"] {
            let mut e = env_rans(&format!("rans_{mode}_no_warm_retry"), mode);
            e.opt.machs = vec![0.5];
            e.opt.alphas_deg = vec![0.0];
            let out = run_all(&e.setup(), &|_| {}).unwrap();
            if mode == "diverge" {
                let r = out[0].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[0].error));
                assert!(r.converged && r.warnings.iter().any(|w| w.starts_with("[IY-F527]")), "{r:?}");
                assert!(!r.warnings.iter().any(|w| w.contains("IY-F551")), "{:?}", r.warnings);
            } else {
                let msg = out[0].error.as_ref().expect("diverged twice");
                assert!(msg.starts_with("[IY-F118]") && !msg.contains("IY-F551"), "{msg}");
            }
            // The first attempt has neither the cap of 20 nor the line; the repeat has both, the line once.
            assert_eq!(
                su2_stages(&e),
                ["0.500000 0.000000 history_startup cons=0", "0.500000 0.000000 history cons=0", "0.500000 0.000000 history cons=1"],
                "{mode}"
            );
            for (head, lines) in su2_inputs(&e).iter().filter(|(h, _)| h.starts_with("0.500000 0.000000 history ")) {
                let capped = lines.iter().any(|l| l == "CFL_ADAPT_PARAM= ( 0.5, 1.2, 1.000, 20.0 )");
                let turb: Vec<&String> = lines.iter().filter(|l| l.starts_with("CFL_REDUCTION_TURB=")).collect();
                assert_eq!(turb.len(), usize::from(capped), "{mode} {head}: {turb:?}");
                assert!(turb.iter().all(|l| *l == "CFL_REDUCTION_TURB= 0.2"));
            }
        }
    }

    /// The other two causes of the fall back to the freestream, an exit of SU2 (`warmfail`) and a history that is classified
    /// diverged without the divergence rule killing it (`warmdiv`), are not run again with the CFL of the SA equation reduced.
    #[test]
    fn a_warm_start_that_fails_by_another_cause_is_solved_from_the_freestream_without_the_retry_of_the_sa_cfl() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        for (mode, why, calls) in [("warmfail", "SU2 exited with", 2 * 2 + 4 * 3), ("warmdiv", "classified diverged", 2 + 1 + 2)] {
            let mut e = env_rans(&format!("rans_{mode}_no_warm_retry"), mode);
            if mode == "warmdiv" {
                e.opt.machs = vec![0.5];
                e.opt.alphas_deg = vec![0.0, 4.0];
            }
            let out = run_all(&e.setup(), &|_| {}).unwrap();
            assert_eq!(e.calls().len(), calls, "{mode}: {:?}", e.calls());
            let warm_cases: Vec<&CaseOutcome> = out.iter().filter(|o| o.spec.alpha_deg > 0.0).collect();
            assert!(!warm_cases.is_empty());
            for o in warm_cases {
                let r = o.result.as_ref().unwrap_or_else(|| panic!("{mode}: {:?}", o.error));
                assert!(r.converged && !o.warm, "{mode}: {r:?}");
                let f525 = r.warnings.iter().filter(|w| w.starts_with("[IY-F525] the warm start failed (") && w.contains(why)).count();
                assert_eq!(f525, 1, "{mode}: {:?}", r.warnings);
                assert!(!r.warnings.iter().any(|w| w.contains("IY-F551")), "{mode}: {:?}", r.warnings);
            }
            assert!(!su2_stages(&e).iter().any(|s| s.contains(" at=1")), "{mode}: {:?}", su2_stages(&e));
        }
    }

    /// A RANS case on which the density stalls from the first row the stall verdict is asked on, with an energy residual that
    /// climbs: the classification of the history so far is `diverged` there, which the runner's own divergence rule does not see
    /// (the nd01 shape of the 1f study). `stall_live` keeps climbing to the end of its 120 rows; `stall_trans` climbs until row 45
    /// and falls back. Both are written row by row, like SU2.
    fn env_stall(name: &str, mode: &str) -> Env {
        let mut e = env_rans(name, mode);
        e.opt.machs = vec![0.5];
        e.opt.alphas_deg = vec![0.0];
        e.opt.min_iterations = 40;
        e.opt.iterations = 1000;
        e
    }

    fn classify_rows(e: &Env, h: &History, n: usize) -> Classification {
        let setup = e.setup();
        let spec = CaseSpec::new(0.5, 0.0);
        let cold = Reference::from_history(&History::read(&spec.dir(&setup.work).join("history_startup.csv")).unwrap());
        let run = assessed_run(&setup, &spec, length_ratio(&setup, 0.5), Reference::default(), false);
        let reference = ResidualPeak { rho: -1.0, nu: -4.0 };
        let p = h.prefix(n);
        classify(&p, n, &Run { reference: rans_levels(&cold, reference, &p), ..run }, &Criteria::default())
    }

    #[test]
    fn a_rans_stall_does_not_stop_a_case_that_is_classified_diverged_and_the_case_fails_on_that_classification() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env_stall("rans_stall_live", "stall_live");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let o = &out[0];
        let dir = o.spec.dir(&e.dir.join("work"));
        let h = History::read(&dir.join("history.csv")).unwrap();
        // The stall verdict holds from the minimum number of iterations on, and the classification is `diverged` there: the stall
        // stop that fired here (the nd01 shape, "failed (early stop)") waits, and SU2 runs to the end of its history.
        let reference = ResidualPeak { rho: -1.0, nu: -4.0 };
        let v = rans_verdict(&h.prefix(40), reference, 10, StabilityKind::Pitch, length_ratio(&e.setup(), 0.5));
        assert!(matches!(v, RansVerdict::Stalled(_)), "{v:?}");
        assert_eq!(classify_rows(&e, &h, 40).status, Status::Diverged);
        assert_eq!(h.rows.len(), 120, "the case was not stopped");
        // It fails at the end, on that classification; the record says the same as the message.
        assert!(o.result.is_none());
        let msg = o.error.as_ref().unwrap();
        assert!(msg.starts_with("[IY-F119] not converged (SU2 convergence stop)") && msg.contains("classified diverged"), "{msg}");
        let rec = crate::case::read_failed(&dir).unwrap();
        assert_eq!(rec.convergence.status, Status::Diverged);
        assert!(msg.contains(&rec.convergence.reason), "the message names the reason of the record:\n{msg}\n{}", rec.convergence.reason);
        assert_eq!(o.convergence().status, Status::Diverged);
        assert_eq!(rec.convergence, o.assessment);
    }

    #[test]
    fn a_rans_stall_stop_waits_for_a_classification_that_is_not_diverged_and_then_keeps_the_case() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env_stall("rans_stall_trans", "stall_trans");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[0].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[0].error));
        let dir = out[0].spec.dir(&e.dir.join("work"));
        let h = History::read(&dir.join("history.csv")).unwrap();
        // Stalled from row 40 on (the minimum number of iterations); diverged from about row 34 until the energy residual has fallen
        // back; the stop comes at the first row at which the classification is neither, and the case is judged there.
        let judged = r.convergence.rows_judged;
        assert!(r.stalled && !r.converged && r.limit_cycle, "{r:?}");
        assert!(judged > 40 && judged < 120 && r.iterations >= judged && r.iterations < 120, "judged {judged}, ended {}", r.iterations);
        assert_eq!(classify_rows(&e, &h, 40).status, Status::Diverged, "the old stall stop would have fired at row 40, judged diverged");
        assert_eq!(classify_rows(&e, &h, judged - 1).status, Status::Diverged, "the row before the stop is still diverged");
        assert!(!matches!(r.convergence.status, Status::Diverged | Status::Unknown), "{:?}", r.convergence.status);
        assert!(r.warnings.iter().any(|w| w.starts_with("[IY-F520]")), "{:?}", r.warnings);
    }

    #[test]
    fn a_failed_case_records_the_classification_it_failed_on_and_not_a_second_judgement_of_its_file() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        // alpha = 0 converges; alpha = 4 restarts from it and its density residual stays 1.5 orders above the peak of the cold start
        // that its chain descends from: `diverged` for the classification of the case, which knows the peaks of the chain. The
        // file alone, without them, is not diverged (a constant residual): the record must not be made from the file.
        let mut e = env("ehigh", "ehigh");
        e.opt.machs = vec![0.5];
        e.opt.alphas_deg = vec![0.0, 4.0];
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        assert!(out[0].result.is_some() && out[1].result.is_none() && out[1].warm);
        let msg = out[1].error.as_ref().unwrap();
        assert!(msg.starts_with("[IY-F119] not converged (iteration limit)") && msg.contains("classified diverged"), "{msg}");
        assert_ne!(assess_failed(&e.setup(), &out[1].spec).status, Status::Diverged, "the file on its own does not say diverged");
        let rec = crate::case::read_failed(&out[1].spec.dir(&e.dir.join("work"))).unwrap();
        assert_eq!(rec.convergence.status, Status::Diverged, "{}", rec.convergence.reason);
        assert!(msg.contains(&rec.convergence.reason), "{msg}\n{}", rec.convergence.reason);
        assert_eq!(out[1].convergence().status, Status::Diverged);
    }

    #[test]
    fn the_end_of_a_rans_case_is_decided_by_the_classification_before_the_verdict_keeps_its_flags() {
        let class = |status| Classification { status, reason: "why".into(), ..Default::default() };
        let (conv, unfin, stalled, diverged, unknown) =
            (class(Status::Converged), class(Status::Unfinished), class(Status::Stalled), class(Status::Diverged), class(Status::Unknown));
        // confirmed, or stopped on it
        assert_eq!(rans_end(RansVerdict::Converged, false, &conv), RansEnd::Converged);
        assert_eq!(rans_end(RansVerdict::Converged, true, &conv), RansEnd::Converged);
        // a `Converged` verdict at the end of a run that the classification does not confirm is kept, or failed
        assert!(matches!(rans_end(RansVerdict::Converged, false, &stalled), RansEnd::Kept(_)));
        assert!(matches!(rans_end(RansVerdict::Converged, false, &diverged), RansEnd::Unusable(_)));
        // a limit cycle and a stall keep their flags unless the classification is diverged or unknown, after a stop as well
        assert_eq!(rans_end(RansVerdict::LimitCycle, false, &unfin), RansEnd::LimitCycle);
        assert_eq!(rans_end(RansVerdict::LimitCycle, false, &stalled), RansEnd::LimitCycle);
        assert_eq!(rans_end(RansVerdict::Stalled("s".into()), true, &unfin), RansEnd::Stalled("s".into()));
        for verdict in [RansVerdict::LimitCycle, RansVerdict::Stalled("s".into()), RansVerdict::Rejected("r".into()), RansVerdict::Converged] {
            for (stopped, c) in [(false, &diverged), (true, &diverged), (false, &unknown), (true, &unknown)] {
                // (a stop on a `Converged` verdict is made only when the classification is converged: it does not occur)
                if stopped && verdict == RansVerdict::Converged {
                    continue;
                }
                let end = rans_end(verdict.clone(), stopped, c);
                assert!(matches!(&end, RansEnd::Unusable(w) if w.contains("classified")), "{verdict:?} stopped {stopped} {:?}: {end:?}", c.status);
            }
        }
        // a rejected verdict is kept by any status the table can use
        assert_eq!(rans_end(RansVerdict::Rejected("r".into()), false, &unfin), RansEnd::Kept("r".into()));
    }

    fn sample_model() -> aero::AeroModel {
        use geom::sample::SampleRocket;
        let g = geom::extract(&SampleRocket::default().mesh(), &geom::ExtractOptions::default()).unwrap();
        aero::AeroModel::new(g, aero::AeroOptions { mach_max: 3.0, mach_step: 0.25, alpha_max_deg: 16.0, alpha_step_deg: 2.0, ..Default::default() })
    }

    /// Axisymmetric table of the outcomes, built the way `lib.rs` does (base decision included).
    fn table_of(e: &Env, out: &[CaseOutcome], model: &aero::AeroModel) -> (aero::AeroTable, bool) {
        let missing = crate::rans_markers_missing(out.iter().filter_map(|o| o.result.as_ref()));
        let base = crate::table_base_from_cfd(e.opt.base_from_cfd(), missing);
        let pts: Vec<SolvedPoint> =
            out.iter().map(|o| SolvedPoint { mach: o.spec.mach, alpha_deg: o.spec.alpha_deg, coeffs: o.result.as_ref().map(|r| r.coeffs) }).collect();
        let t = crate::table::build_from_points_roll(&pts, model, FlowModel::Rans, "h".into(), aero::Extrapolation::Linear, &[], base, false).unwrap().0;
        (t, base)
    }

    /// Marker columns present: the axial coefficient is the wall marker (the row the totals come from), the table adds
    /// the Barrowman base; with `rans_base = "cfd"` it is wall + base and the table adds no base; a changed base
    /// treatment re-runs the finished cases.
    #[test]
    fn rans_marker_columns_decide_the_base_term_of_the_table() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let mut e = env_rans("rans_markers", "markers");
        let model = sample_model();
        let b = model.cd0(0.5, false);
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let n_calls = e.calls().len();
        // Converged cases: the row the totals come from (the last row read, wall 0.2 + i 1e-6 with i <= 39 when the
        // early stop reads a partial history), base 0.1.
        for o in &out {
            let r = o.result.as_ref().unwrap();
            let a = r.axial.expect("RANS cases record the markers");
            let wall = a.wall_cfx.unwrap();
            assert!((0.2..=0.2 + 39e-6 + 1e-12).contains(&wall) && (a.base_cfx.unwrap() - 0.1).abs() < 1e-12, "{a:?}");
            assert!(!a.base_in_cfx && !a.markers_missing);
            assert!((r.coeffs.ca - wall).abs() < 1e-9, "ca {} is the wall marker of the same row", r.coeffs.ca);
            assert!(done(&e, o)["axial"]["wall_cfx"].is_number() && done(&e, o)["axial"]["base_in_cfx"] == false);
        }
        let wall_at = |out: &[CaseOutcome]| {
            let o = out.iter().find(|o| o.spec.mach == 0.5 && o.spec.alpha_deg == 0.0).expect("case M 0.5, alpha 0");
            o.result.as_ref().unwrap().axial.unwrap().wall_cfx.unwrap()
        };
        let (t, base) = table_of(&e, &out, &model);
        assert!(!base);
        let wall = wall_at(&out);
        assert!(
            (t.lookup(0.5, 0.0).ca_off
                - (wall + b.base + b.extra + (crate::forces::roughness_increment(&model, 0.5) + crate::forces::fin_edge_increment(&model, 0.5, false))))
            .abs()
                < 1e-6,
            "{}",
            t.lookup(0.5, 0.0).ca_off
        );
        // rans_base = "cfd": wall + base, and no Barrowman base on top.
        e.opt.rans_base = crate::config::RansBase::Cfd;
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        assert!(e.calls().len() > n_calls, "the base treatment is part of the case hash");
        for o in &out {
            let r = o.result.as_ref().unwrap();
            let a = r.axial.unwrap();
            assert!(a.base_in_cfx && !a.markers_missing);
            assert!((r.coeffs.ca - (a.wall_cfx.unwrap() + 0.1)).abs() < 1e-9, "ca {}", r.coeffs.ca);
        }
        let (t, base) = table_of(&e, &out, &model);
        assert!(base);
        let wall = wall_at(&out);
        assert!(
            (t.lookup(0.5, 0.0).ca_off
                - (wall + 0.1 + b.extra + (crate::forces::roughness_increment(&model, 0.5) + crate::forces::fin_edge_increment(&model, 0.5, false))))
            .abs()
                < 1e-6
        );
    }

    /// No marker columns: the monitored total holds the base cap, so the table must not add the Barrowman base.
    #[test]
    fn rans_without_marker_columns_uses_the_total_and_adds_no_base() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env_rans("rans_nomarkers", "ok");
        let model = sample_model();
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        for o in &out {
            let r = o.result.as_ref().unwrap();
            let a = r.axial.unwrap();
            assert!(a.wall_cfx.is_none() && a.base_cfx.is_none() && a.base_in_cfx && a.markers_missing, "{a:?}");
            assert!((r.coeffs.ca - 0.3).abs() < 1e-12);
            assert_eq!(done(&e, o)["axial"]["base_in_cfx"], true);
            assert!(done(&e, o)["axial"].get("wall_cfx").is_some_and(|v| v.is_null()));
        }
        let (t, base) = table_of(&e, &out, &model);
        assert!(base, "no double count of the base");
        let b = model.cd0(0.5, false);
        assert!(
            (t.lookup(0.5, 0.0).ca_off
                - (0.3 + b.extra + (crate::forces::roughness_increment(&model, 0.5) + crate::forces::fin_edge_increment(&model, 0.5, false))))
            .abs()
                < 1e-6
        );
    }

    /// Limit cycle: the markers are averaged over the window the totals are averaged over.
    #[test]
    fn rans_limit_cycle_markers_use_the_window_of_the_totals() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env_rans("rans_mk_cycle", "markers_cycle");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r0 = out[0].result.as_ref().expect("limit cycle accepted");
        assert!(r0.limit_cycle);
        let a = r0.axial.unwrap();
        assert!((a.wall_cfx.unwrap() - 0.201).abs() < 1e-9 && (r0.coeffs.ca - 0.201).abs() < 1e-9, "{a:?} {}", r0.coeffs.ca);
        assert!((a.base_cfx.unwrap() - 0.1).abs() < 1e-12);
    }

    #[test]
    fn euler_done_json_has_no_axial_record() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env("euler_noaxial", "ok");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        assert!(out.iter().all(|o| o.result.as_ref().unwrap().axial.is_none() && done(&e, o).get("axial").is_none()));
    }

    fn hist(rows: &[(f64, f64, f64, f64, f64)]) -> History {
        let mut t = String::from("\"Inner_Iter\",\"rms[Rho]\",\"rms[nu]\",\"CFx\",\"CFz\",\"CMy\"\n");
        for (i, (r, nu, fx, fz, my)) in rows.iter().enumerate() {
            t += &format!("{i},{r},{nu},{fx},{fz},{my}\n");
        }
        History::parse(&t).unwrap()
    }

    /// `n` rows, residuals linear from (rho0, nu0) to (rho1, nu1) and then flat, constant coefficients unless `cycle`.
    fn ramp(n: usize, rho: (f64, f64), nu: (f64, f64), cycle: f64) -> History {
        let rows: Vec<_> = (0..n)
            .map(|i| {
                // linear, then flat over the last RANS_RESIDUAL_ROWS rows (the rows the drops are measured on)
                let f = (i as f64 / n.saturating_sub(RANS_RESIDUAL_ROWS + 1).max(1) as f64).min(1.0);
                let c = if i % 2 == 1 { cycle } else { 0.0 };
                (rho.0 + (rho.1 - rho.0) * f, nu.0 + (nu.1 - nu.0) * f, 0.3 + c, 0.2, -1.6)
            })
            .collect();
        hist(&rows)
    }

    #[test]
    fn rans_acceptance_rule() {
        let k = StabilityKind::Pitch;
        let reference = ResidualPeak { rho: -1.0, nu: -4.0 };
        // Warm chain: judged against the cold reference, not the run's own (low) peak. Own drop 1.1 orders,
        // 3.1 below the reference: converged; 2.9 below the reference (own drop 2.9): only a limit cycle.
        assert_eq!(rans_verdict(&ramp(50, (-3.0, -4.1), (-6.0, -7.0), 0.0), reference, 20, k, 18.0), RansVerdict::Converged);
        assert_eq!(rans_verdict(&ramp(50, (-1.0, -3.9), (-6.0, -7.0), 0.0), reference, 20, k, 18.0), RansVerdict::LimitCycle);
        // Less than 2 orders below the reference: rejected even with flat coefficients.
        assert!(matches!(rans_verdict(&ramp(50, (-1.5, -2.9), (-6.0, -7.0), 0.0), reference, 20, k, 18.0), RansVerdict::Rejected(_)));
        // A run whose own peak is above the reference is judged like a cold start, from its own peak (3.7 orders;
        // 2.2 below the cold reference).
        assert_eq!(rans_verdict(&ramp(50, (0.5, -3.2), (-6.0, -7.0), 0.0), reference, 20, k, 18.0), RansVerdict::Converged);
        assert_eq!(effective_reference(reference, &ramp(10, (0.5, -3.2), (-6.0, -7.0), 0.0)), ResidualPeak { rho: 0.5, nu: -4.0 });
        // The SA residual must drop 2 orders too: with 1.5 orders the case is at most a limit cycle.
        assert_eq!(rans_verdict(&ramp(50, (-3.0, -6.0), (-4.0, -5.5), 0.0), reference, 20, k, 18.0), RansVerdict::LimitCycle);
        let v = rans_verdict(&ramp(50, (-1.0, -2.5), (-4.0, -5.5), 0.0), reference, 20, k, 18.0);
        assert!(matches!(&v, RansVerdict::Rejected(m) if m.contains("SA residual 1.5") && m.contains("density residual 1.5")), "{v:?}");
        assert_eq!(rans_verdict(&ramp(50, (-3.0, -6.0), (-4.0, -6.1), 0.0), reference, 20, k, 18.0), RansVerdict::Converged);
        // Limit cycle: 2 orders and a spread within 1 % of the force scale; a larger spread is rejected.
        assert_eq!(rans_verdict(&ramp(50, (-2.0, -3.5), (-5.0, -5.5), 0.002), reference, 20, k, 18.0), RansVerdict::LimitCycle);
        assert!(matches!(rans_verdict(&ramp(50, (-2.0, -3.5), (-5.0, -5.5), 0.02), reference, 20, k, 18.0), RansVerdict::Rejected(_)));
        assert!(matches!(rans_verdict(&ramp(50, (-2.0, -2.5), (-5.0, -5.5), 0.002), reference, 20, k, 18.0), RansVerdict::Rejected(_)));
        // A converged residual with an oscillating force is a limit cycle, not converged.
        assert_eq!(rans_verdict(&ramp(50, (-3.0, -6.0), (-4.0, -7.0), 0.002), reference, 20, k, 18.0), RansVerdict::LimitCycle);
    }

    #[test]
    fn yplus_percentile_and_restart_kind() {
        let vtk = "# vtk DataFile Version 3.0\nvtk output\nASCII\nDATASET UNSTRUCTURED_GRID\nPOINTS 5 double\n0 0 0 0.25 0 0 0.5 0 0\n0.75 0 0 1 0 0\nCELLS 1 2\n1 0\nPOINT_DATA 5\nSCALARS Density double 1\nLOOKUP_TABLE default\n1 1 1 1 1\nSCALARS Y_Plus double 1\nLOOKUP_TABLE default\n0.5 1.0 2.0 4.0\n90\n";
        // The base point (largest x, y+ 90) is left out; the 95th percentile of [0.5, 1, 2, 4] is 4.
        assert_eq!(wall_yplus_p95(vtk), Some(4.0));
        assert_eq!(wall_yplus_p95("# vtk\nPOINTS 1 double\n0 0 0\n"), None);
        let dir = TempDir::new("restart_kind");
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("rans.dat"), b"\x00\x01Density\x00Nu_Tilde\x00").unwrap();
        std::fs::write(dir.join("euler.dat"), b"\x00\x01Density\x00Energy\x00").unwrap();
        assert!(restart_has_turbulence(&dir.join("rans.dat")) && !restart_has_turbulence(&dir.join("euler.dat")));
        assert!(!restart_has_turbulence(&dir.join("missing.dat")));
    }

    /// Flat-plate model (TMR 273 x 193, M 0.2): the drag converges like `exp(-i / 310)`, the density residual by one
    /// order per 1320 iterations. The flatness check alone accepts at about 1500 iterations with the drag still
    /// about 1.9 % high; with the trend extrapolation the accepted drag is within 0.5 %.
    #[test]
    fn rans_slow_drift_is_not_accepted_until_the_trend_has_settled() {
        let reference = ResidualPeak { rho: -2.7, nu: -5.36 };
        let cd = |i: f64| 0.003 * (1.0 + 2.0 * (-i / 310.0).exp());
        let mut t = String::from("\"Inner_Iter\",\"rms[Rho]\",\"rms[nu]\",\"CFx\",\"CFz\",\"CMy\"\n");
        for i in 0..6000 {
            let x = i as f64;
            t += &format!("{i},{},{},{},0.0,0.0\n", -4.0 - x / 1320.0, -7.0 - x / 1100.0, cd(x));
        }
        let full = History::parse(&t).unwrap();
        let at = |n: usize| History { columns: full.columns.clone(), rows: full.rows[..n].to_vec() };
        let k = StabilityKind::Pitch;
        let first = |f: &dyn Fn(&History) -> bool| (400..6000).step_by(10).find(|&n| f(&at(n))).unwrap();
        let flat = first(&|h| h.rans_coefficients_stable(200, k, 18.0));
        let err = |n: usize| cd(n as f64 - 1.0) / 0.003 - 1.0;
        assert!(err(flat) > 0.01, "flatness alone stops at {flat} with {:.3} %", 100.0 * err(flat));
        assert!(!matches!(rans_verdict(&at(flat), reference, 200, k, 18.0), RansVerdict::Converged));
        let conv = first(&|h| rans_verdict(h, reference, 200, k, 18.0) == RansVerdict::Converged);
        assert!(err(conv) < 0.005 && conv > flat, "converged at {conv} with {:.3} % (flat at {flat})", 100.0 * err(conv));
        // Without residual decay the trend is followed for two windows: a creep of 6e-7 per row (2.4e-4 over 400 rows) is
        // settled, one of 6e-6 per row (2.4e-3) is not, although it is flat over the window.
        let stalled = |creep: f64| {
            let mut t = String::from("\"Inner_Iter\",\"rms[Rho]\",\"rms[nu]\",\"CFx\",\"CFz\",\"CMy\"\n");
            for i in 0..600 {
                t += &format!("{i},-6.0,-8.0,{},0.0,0.0\n", 0.3 + creep * i as f64);
            }
            History::parse(&t).unwrap()
        };
        assert!(stalled(6e-7).rans_trend_settled(200, k, 18.0));
        assert!(stalled(6e-6).rans_coefficients_stable(200, k, 18.0) && !stalled(6e-6).rans_trend_settled(200, k, 18.0));
    }

    #[test]
    fn rans_divergence_is_retried_conservatively_then_fails() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let stages = |e: &Env| std::fs::read_to_string(e.dir.join("stages")).unwrap_or_default();
        // Diverges with the normal settings, converges with the conservative ones (startup not repeated).
        let mut e = env_rans("rans_diverge", "diverge");
        e.opt.machs = vec![0.5];
        e.opt.alphas_deg = vec![0.0, 4.0];
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[0].result.as_ref().unwrap_or_else(|| panic!("{:?} {}", out[0].error, stages(&e)));
        assert!(
            r.converged
                && r.warnings.iter().any(|w| w.contains("second-order stage diverged")
                    && w.contains("SA residual rose")
                    && w.contains("capped at 20 instead of 200")
                    && w.contains("SA equation at 0.2 of the flow CFL instead of 1")),
            "{r:?}"
        );
        let st = stages(&e);
        assert_eq!(
            st.lines().filter(|l| l.starts_with("0.500000 0.000000")).collect::<Vec<_>>(),
            ["0.500000 0.000000 history_startup cons=0", "0.500000 0.000000 history cons=0", "0.500000 0.000000 history cons=1"]
        );
        // The warm alpha = 4 case does not diverge and seeds from the retried solution.
        assert!(out[1].warm && out[1].result.as_ref().unwrap().converged);
        assert!(!out[0].spec.dir(&e.dir.join("work")).join(crate::su2cfg::STARTUP_RESTART).exists());
        // Diverges with both: failed with the reason, after one retry, not after the iteration limit.
        let mut e = env_rans("rans_diverge2", "diverge2");
        e.opt.machs = vec![0.5];
        e.opt.alphas_deg = vec![0.0, 4.0];
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let msg = out[0].error.as_ref().unwrap();
        assert!(out[0].result.is_none() && msg.contains("diverged twice") && msg.contains("SA residual rose"), "{msg}");
        assert_eq!(stages(&e).lines().filter(|l| l.starts_with("0.500000 0.000000 history ")).count(), 2);
        assert!(failure_summary(&out)[0].starts_with("error[IY-F118]: aero.cfd: case m0.500_a00.00 failed: diverged twice"), "{:?}", failure_summary(&out));
    }

    #[test]
    fn killed_su2_names_the_signal_and_the_memory_hint() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let mut e = env_rans("rans_kill9", "kill9");
        e.opt.machs = vec![0.5];
        e.opt.alphas_deg = vec![0.0, 4.0];
        std::fs::write(e.dir.join("mesh_stats.json"), r#"{"nodes": 405590, "cells": 901081}"#).unwrap();
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let msg = out[0].error.as_ref().unwrap();
        assert!(msg.starts_with("[IY-F120] SU2 was killed by signal 9 (SIGKILL; most likely out of memory: about ") && msg.contains("GB per case"), "{msg}");
        assert!(msg.contains("lower parallel_cases or ranks_per_case"), "{msg}");
        let sum = failure_summary(&out);
        assert!(sum.iter().any(|l| l.starts_with("error[IY-F120]: aero.cfd: case m0.500_a00.00 failed: SU2 was killed by signal 9")), "{sum:?}");
        // mpirun reports a killed rank in its log and exits with an ordinary code.
        use std::os::unix::process::ExitStatusExt;
        let st = std::process::ExitStatus::from_raw(1 << 8);
        let log = "prterun noticed that process rank 2 with PID 0 on node kuro exited on signal 9 (Killed).";
        assert_eq!(killing_signal(&st, log), Some(9));
        assert_eq!(killing_signal(&std::process::ExitStatus::from_raw(137 << 8), ""), Some(9));
        assert_eq!(killing_signal(&std::process::ExitStatus::from_raw(9), ""), Some(9));
        assert_eq!(killing_signal(&st, "Error: boom"), None);
    }

    #[test]
    fn rans_stalled_residual_with_stationary_coefficients_is_accepted_unconverged() {
        let k = StabilityKind::Pitch;
        let reference = ResidualPeak { rho: -3.5, nu: -7.0 };
        // Residual chattering between -4.1 and -5.9 (the sample rocket at M 0.8), forces with a small oscillation.
        let mk = |n: usize, cfx_slope: f64, rho_slope: f64| {
            let mut t = String::from("\"Inner_Iter\",\"rms[Rho]\",\"rms[nu]\",\"CFx\",\"CFz\",\"CMy\"\n");
            for i in 0..n {
                let rho = if i % 40 < 8 { -5.9 } else { -4.4 } - rho_slope * i as f64;
                let w = 1e-4 * ((i % 7) as f64 - 3.0);
                t += &format!("{i},{rho},-8.3,{},{},{}\n", 0.39 + w + cfx_slope * i as f64, 0.1 + w, -1.2 - 12.0 * w);
            }
            History::parse(&t).unwrap()
        };
        let v = rans_verdict(&mk(800, 0.0, 0.0), reference, 200, k, 18.0);
        let RansVerdict::Stalled(why) = &v else { panic!("{v:?}") };
        assert!(why.contains("residual stalled 0.9 orders"), "{why}");
        assert!(why.contains("CFx 0.39") && why.contains("inter-quartile range"), "{why}");
        // The drop recorded with the verdict is the median one (-3.5 - -4.4), not the worst of the last rows.
        assert!((rans_verdict_drop(&mk(800, 0.0, 0.0), reference, 200, &v).unwrap() - 0.9).abs() < 1e-9);
        assert!((rans_verdict_drop(&mk(800, 0.0, 0.0), reference, 200, &RansVerdict::Converged).unwrap() - 0.9).abs() < 1e-9);
        assert!((rans_density_drop(&ramp(50, (-1.0, -4.1), (-6.0, -7.0), 0.0), reference).unwrap() - 3.1).abs() < 1e-9, "own peak -1 above the reference");
        // Too few rows for two windows: not yet.
        assert!(!matches!(rans_verdict(&mk(350, 0.0, 0.0), reference, 200, k, 18.0), RansVerdict::Stalled(_)));
        // A force that still drifts (5e-6 per iteration: 4e-3 over two windows of the 400 rows the stall is judged on, 1 % of
        // CFx) is not stationary.
        assert!(matches!(rans_verdict(&mk(800, 5e-6, 0.0), reference, 200, k, 18.0), RansVerdict::Rejected(_)));
        // A residual that is still falling is not stalled (it may converge).
        assert!(!matches!(rans_verdict(&mk(800, 0.0, 0.002), reference, 200, k, 18.0), RansVerdict::Stalled(_)));
        // Stalled at the level of the reference (no drop): rejected.
        let high = ResidualPeak { rho: -4.6, nu: -7.0 };
        assert!(matches!(rans_verdict(&mk(800, 0.0, 0.0), high, 200, k, 18.0), RansVerdict::Rejected(_)));
    }

    #[test]
    fn a_stopped_case_is_judged_at_the_stop_decision() {
        let h = hist(&[(-1.0, -4.0, 0.3, 0.2, -1.6), (-5.0, -8.0, 0.3, 0.2, -1.6), (-2.0, -5.0, 0.9, 0.2, -1.6)]);
        let (j, v) = judged_at_stop(&h, Some((2, "decided")), |_| panic!("not judged again"));
        assert_eq!((j.rows.len(), v), (2, "decided"));
        let (j, v) = judged_at_stop(&h, None, |h| h.rows.len());
        assert_eq!((j.rows.len(), v), (3, 3));
        // A decision beyond the history (cannot happen) falls back to judging the whole history.
        assert_eq!(judged_at_stop(&h, Some((9, 0)), |_| 1).1, 1);
    }

    /// A history of `n` rows with the given residual levels per row and constant coefficients (CFx 0.3, CFz 0.2, CMy -1.6):
    /// `Inner_Iter`, `rms[Rho]`, `rms[RhoV]` and, with `nu`, `rms[nu]`.
    fn levels_hist(n: usize, rho: impl Fn(usize) -> f64, rhov: impl Fn(usize) -> f64, nu: Option<&dyn Fn(usize) -> f64>) -> History {
        let mut t = String::from(if nu.is_some() {
            "\"Inner_Iter\",\"rms[Rho]\",\"rms[RhoV]\",\"rms[nu]\",\"CFx\",\"CFz\",\"CMy\"\n"
        } else {
            "\"Inner_Iter\",\"rms[Rho]\",\"rms[RhoV]\",\"CFx\",\"CFz\",\"CMy\"\n"
        });
        for i in 0..n {
            match nu {
                Some(nu) => t += &format!("{i},{},{},{},0.3,0.2,-1.6\n", rho(i), rhov(i), nu(i)),
                None => t += &format!("{i},{},{},0.3,0.2,-1.6\n", rho(i), rhov(i)),
            }
        }
        History::parse(&t).unwrap()
    }

    /// The first number of rows `n` (from `from` up) at which `f` holds for the first `n` rows of `h`.
    fn first_rows<T>(h: &History, from: usize, f: impl Fn(&History) -> Option<T>) -> Option<(usize, T)> {
        (from..=h.rows.len()).find_map(|n| f(&h.prefix(n)).map(|v| (n, v)))
    }

    #[test]
    fn no_euler_decision_comes_before_min_iterations() {
        let run = Run { window: 60, length_ratio: 10.0, target: Some(-6.0), ..Default::default() };
        // The stop rule holds from about row 100 (see the next test); with min_iterations 150 the case is stopped at row 150.
        let h = levels_hist(300, |i| (-1.0 - 0.1 * i as f64).max(-12.0), |i| (-1.0 - 0.025 * i as f64).max(-6.0), None);
        let early = EulerStopRule { window: 60, min_iterations: 100, minval: -6.0, kind: StabilityKind::Pitch, length_ratio: 10.0, run: &run };
        let (now, _) = first_rows(&h, 1, |p| euler_stop(p, &early)).unwrap();
        assert!(now < 150, "{now}");
        let late = EulerStopRule { min_iterations: 150, ..early };
        assert_eq!(first_rows(&h, 1, |p| euler_decision(p, &late)), Some((150, EulerDecision::Stop(true))));
    }

    #[test]
    fn the_euler_stop_waits_until_the_classification_is_converged() {
        let run = Run { window: 60, length_ratio: 10.0, target: Some(-6.0), ..Default::default() };
        let rule = EulerStopRule { window: 60, min_iterations: 100, minval: -6.0, kind: StabilityKind::Pitch, length_ratio: 10.0, run: &run };
        // The density falls 0.1 orders per row and is below the target of -6 from row 50; the y-momentum falls 0.025 orders
        // per row and has dropped the 2 orders it needs (and so has the largest of its last 20 rows) at row 100.
        let h = levels_hist(300, |i| (-1.0 - 0.1 * i as f64).max(-12.0), |i| (-1.0 - 0.025 * i as f64).max(-6.0), None);
        let (before, reached) = first_rows(&h, 20, |p| euler_stop_candidate(p, &rule)).expect("the target is reached and the coefficients are flat");
        let (now, reached_now) = first_rows(&h, 20, |p| euler_stop(p, &rule)).expect("the classification becomes converged");
        assert!(reached && reached_now);
        assert!(before <= 70 && now > before + 20, "candidate at {before}, stop at {now}");
        // The stop is at the first row at which the classification says converged, and not before.
        let status = |n: usize| classify(&h, n, &run, &Criteria::default()).status;
        assert_eq!(status(now), Status::Converged);
        assert_ne!(status(now - 1), Status::Converged);
        // The runner sees the rule hold at the row count of a look and judges the case at the first row since the look before: the
        // same row, whether the look was one row or many rows after it.
        for look in [now, now + 1, now + 30, h.rows.len()] {
            let seen = h.prefix(look);
            assert_eq!(first_row(&seen, 1, |p| euler_stop(p, &rule)), Some((now, true)), "look at {look}");
            assert_eq!(first_row(&seen, now - 10, |p| euler_stop(p, &rule)), Some((now, true)), "look at {look}");
        }
        assert_eq!(first_row(&h.prefix(now - 1), 1, |p| euler_stop(p, &rule)), None);
        // An equation that never drops enough keeps the case running to the limit, whatever the density does.
        let stuck = levels_hist(300, |i| (-1.0 - 0.1 * i as f64).max(-12.0), |i| (-1.0 - 0.1 * i as f64).max(-2.5), None);
        assert!(first_rows(&stuck, 20, |p| euler_stop_candidate(p, &rule)).is_some());
        assert!(first_rows(&stuck, 20, |p| euler_stop(p, &rule)).is_none());
        // Practically converged (the density 3 orders down but short of the target) is held to the same rule.
        let rule = EulerStopRule { minval: -14.0, ..rule };
        let plateau = |lag: f64| levels_hist(300, move |i| (-1.0 - 0.1 * i as f64).max(-5.2), move |i| (-1.0 - lag * i as f64).max(-4.0), None);
        let (p, reached) = first_rows(&plateau(0.05), 20, |q| euler_stop_candidate(q, &rule)).unwrap();
        assert!(!reached && p >= 100);
        let (s, reached) = first_rows(&plateau(0.05), 20, |q| euler_stop(q, &rule)).unwrap();
        assert!(!reached && s >= p);
        assert!(first_rows(&levels_hist(300, |i| (-1.0 - 0.1 * i as f64).max(-5.2), |i| (-1.0 - 0.1 * i as f64).max(-2.5), None), 20, |q| euler_stop(
            q, &rule
        ))
        .is_none());
    }

    #[test]
    fn the_rans_stop_on_a_converged_verdict_waits_for_the_classification_and_a_stall_does_not() {
        let reference = ResidualPeak { rho: -1.0, nu: -4.0 };
        let cold = Reference::from_peak(reference);
        let run = Run { window: 20, length_ratio: 18.0, ..Default::default() };
        let rule = RansStopRule { reference, window: 20, min_iterations: 40, kind: StabilityKind::Pitch, length_ratio: 18.0, cold: &cold, run: &run };
        // Density and SA fall far enough at row 60, the coefficients are flat: the verdict is `Converged`. The y-momentum
        // falls 1 order only, the 2 it needs never come: the case is not stopped.
        let rho = |i: usize| (-1.0 - 0.1 * i as f64).max(-6.0);
        let nu = |i: usize| (-4.0 - 0.1 * i as f64).max(-9.0);
        let lagging = levels_hist(200, rho, |i| (-1.0 - 0.1 * i as f64).max(-2.0), Some(&nu));
        assert!(matches!(first_rows(&lagging, 40, |p| rans_stop_candidate(p, &rule)), Some((_, RansVerdict::Converged))));
        assert!(first_rows(&lagging, 40, |p| rans_stop(p, &rule)).is_none());
        // The y-momentum falls 0.025 orders per row: it is 2 orders down at row 80, and the largest of its last 20 rows is 2 orders
        // down at row 100. The verdict is `Converged` from the minimum number of iterations on; the stop comes 60 rows later.
        let good = levels_hist(200, rho, |i| (-1.0 - 0.025 * i as f64).max(-4.0), Some(&nu));
        let (before, _) = first_rows(&good, 40, |p| rans_stop_candidate(p, &rule)).unwrap();
        let (now, v) = first_rows(&good, 40, |p| rans_stop(p, &rule)).unwrap();
        assert_eq!(v, RansVerdict::Converged);
        assert!(before <= 60 && now >= 100 && now > before + 30, "candidate at {before}, stop at {now}");
        // the row at which the stop comes is the first at which the classification is converged
        let run_at = |p: &History| Run { reference: rans_levels(&cold, reference, p), ..run.clone() };
        let status = |n: usize| classify(&good.prefix(n), n, &run_at(&good.prefix(n)), &Criteria::default()).status;
        assert_eq!(status(now), Status::Converged);
        assert_ne!(status(now - 1), Status::Converged);
        assert_eq!(first_row(&good, before, |p| rans_stop(p, &rule)), Some((now, RansVerdict::Converged)));
        // A stalled residual stops the case as before, whatever the classification says.
        let stalled = {
            let mut t = String::from("\"Inner_Iter\",\"rms[Rho]\",\"rms[nu]\",\"CFx\",\"CFz\",\"CMy\"\n");
            for i in 0..800 {
                let rho = if i % 40 < 8 { -5.9 } else { -4.4 };
                let w = 1e-4 * ((i % 7) as f64 - 3.0);
                t += &format!("{i},{rho},-8.3,{},{},{}\n", 0.39 + w, 0.1 + w, -1.2 - 12.0 * w);
            }
            History::parse(&t).unwrap()
        };
        let cold = Reference::from_peak(ResidualPeak { rho: -3.5, nu: -7.0 });
        let rule = RansStopRule { reference: ResidualPeak { rho: -3.5, nu: -7.0 }, window: 200, min_iterations: 400, cold: &cold, ..rule };
        assert!(matches!(rans_stop(&stalled, &rule), Some(RansVerdict::Stalled(_))));
        assert!(matches!(rans_stop_candidate(&stalled, &rule), Some(RansVerdict::Stalled(_))));
    }

    #[test]
    fn a_rans_case_at_its_residual_floor_is_judged_on_two_windows_of_its_trend() {
        // Residuals 7 and 5 orders below the reference and flat from row 70 on; CFz creeps by 2e-6 per row. Over two windows of
        // 200 rows 8e-4 is to come, within the tolerance of 1.51e-3 (0.5 % of the force scale 0.3, plus 1e-5): converged. The
        // same creep followed over an iteration limit of 4000 rows would be 8e-3.
        let reference = ResidualPeak { rho: -2.0, nu: -4.0 };
        let mut t = String::from("\"Inner_Iter\",\"rms[Rho]\",\"rms[nu]\",\"CFx\",\"CFz\",\"CMy\"\n");
        for i in 0..800 {
            let fz = 0.2 + 2e-6 * i as f64;
            t += &format!("{i},{},{},0.3,{fz},{}\n", (-2.0 - 0.1 * i as f64).max(-9.0), (-4.0 - 0.1 * i as f64).max(-9.0), -10.0 * fz);
        }
        let h = History::parse(&t).unwrap();
        assert_eq!(rans_verdict(&h, reference, 200, StabilityKind::Pitch, 10.0), RansVerdict::Converged);
    }

    /// `n` rows of an Euler-like history: `f(i)` = (density residual, CFx); CFz 0, CMy 0.
    fn cf_hist(n: usize, f: impl Fn(usize) -> (f64, f64)) -> History {
        let mut t = String::from("\"Inner_Iter\",\"rms[Rho]\",\"CFx\",\"CFz\",\"CMy\"\n");
        for i in 0..n {
            let (r, fx) = f(i);
            t += &format!("{i},{r},{fx},0,0\n");
        }
        History::parse(&t).unwrap()
    }

    /// The density falls by 0.05 orders per row to -5, then chatters between -4.7 and -5.3 with CFx between 0.297 and 0.303,
    /// in blocks of 10 rows (the mock's `chatter` mode).
    fn chatter(i: usize) -> (f64, f64) {
        let b = ((i / 10) % 2) as f64;
        if i < 80 {
            (-1.0 - 0.05 * i as f64, 0.3)
        } else {
            (-4.7 - 0.6 * b, 0.297 + 0.006 * b)
        }
    }

    #[test]
    fn a_chattering_euler_history_is_neither_stopped_nor_stall_stopped() {
        let run = Run { window: 30, length_ratio: 10.0, target: Some(-6.0), ..Default::default() };
        let rule = EulerStopRule { window: 30, min_iterations: 100, minval: -6.0, kind: StabilityKind::Pitch, length_ratio: 10.0, run: &run };
        // Classified stalled or a limit cycle from some row on, but the coefficients are not stationary: no decision; the case
        // runs on with its limiter active.
        let h = cf_hist(400, chatter);
        assert!((100..400).any(|n| matches!(classify(&h, n, &run, &Criteria::default()).status, Status::Stalled | Status::LimitCycle)));
        assert!(first_rows(&h, 20, |p| euler_decision(p, &rule)).is_none());
        // Nor a residual that turned and climbs.
        let climbing = cf_hist(300, |i| (if i < 100 { -1.0 - 0.05 * i as f64 } else { -6.0 + 0.02 * (i - 100) as f64 }, chatter(i).1));
        assert!(first_rows(&climbing, 20, |p| euler_decision(p, &rule)).is_none());
    }

    #[test]
    fn a_slowly_converging_euler_case_is_stopped_by_the_stop_rule() {
        let run = Run { window: 30, length_ratio: 10.0, target: Some(-6.0), ..Default::default() };
        let rule = EulerStopRule { window: 30, min_iterations: 100, minval: -14.0, kind: StabilityKind::Pitch, length_ratio: 10.0, run: &run };
        // As the chatter (the residual flat between -4.7 and -5.3 from row 80), but the swing of CFx shrinks by a factor e every 60
        // rows: classified stalled for a while, yet converging. It is stopped by the stop rule.
        let h = cf_hist(600, |i| {
            let (r, _) = chatter(i);
            let b = if (i / 10) % 2 == 0 { -1.0 } else { 1.0 };
            (r, if i < 80 { 0.3 } else { 0.3 + 0.003 * b * (-((i - 80) as f64) / 60.0).exp() })
        });
        let stalled = (100..300).any(|n| matches!(classify(&h, n, &run, &Criteria::default()).status, Status::Stalled | Status::LimitCycle));
        assert!(stalled, "the shrinking swing is classified stalled at some row");
        let (row, d) = first_rows(&h, 20, |p| euler_decision(p, &rule)).expect("stopped");
        assert_eq!(d, EulerDecision::Stop(false), "at {row}");
    }

    #[test]
    fn an_euler_case_stops_on_a_stall_with_stationary_coefficients() {
        let run = Run { window: 30, length_ratio: 10.0, target: Some(-6.0), ..Default::default() };
        let rule = EulerStopRule { window: 30, min_iterations: 100, minval: -6.0, kind: StabilityKind::Pitch, length_ratio: 10.0, run: &run };
        // The density falls by 0.05 orders per row to -3 (2 orders below its peak, short of the 3 it needs) and stays there; CFx
        // constant: stalled with stationary coefficients, stopped at min_iterations.
        let h = cf_hist(300, |i| ((-1.0 - 0.05 * i as f64).max(-3.0), 0.3));
        let Some((row, EulerDecision::Stall(why))) = first_rows(&h, 20, |p| euler_decision(p, &rule)) else { panic!("no stall stop") };
        assert_eq!(row, 100);
        assert!(why.starts_with("classified stalled: ") && why.ends_with("stationary over the last 60 iterations"), "{why}");
    }

    /// An Euler case with the mock in `mode`, `iterations` 400, `min_iterations` 100, `stable_window` 30, one case.
    fn env_one_euler(name: &str, mode: &str) -> Env {
        let mut e = env(name, mode);
        e.opt.machs = vec![0.5];
        e.opt.alphas_deg = vec![0.0];
        (e.opt.iterations, e.opt.min_iterations, e.opt.stable_window) = (400, 100, 30);
        e
    }

    fn stages(e: &Env) -> Vec<String> {
        std::fs::read_to_string(e.dir.join("stages_e")).unwrap_or_default().lines().map(str::to_string).collect()
    }

    #[test]
    fn a_chattering_euler_case_keeps_its_limiter_active_and_is_kept_unconverged_at_the_iteration_limit() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env_one_euler("chatter_kept", "chatter");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[0].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[0].error));
        // One SU2 run with the limiter active throughout: the chatter is neither stopped nor stall-stopped (its coefficients are
        // not stationary); it runs to the iteration limit and is kept with its classification.
        assert_eq!(stages(&e), ["0.500000 0.000000 first"]);
        assert!(!r.converged && !matches!(r.convergence.status, Status::Converged | Status::Diverged | Status::Unknown), "{r:?}");
        assert!(r.iterations >= 400, "{}", r.iterations);
        assert!(r.warnings.iter().any(|w| w.starts_with("[IY-F524] ")), "{r:?}");
        let dir = out[0].spec.dir(&e.dir.join("work"));
        assert!(!std::fs::read_to_string(dir.join("case.cfg")).unwrap().contains("LIMITER_ITER"));
    }

    #[test]
    fn a_stall_stop_ends_an_euler_case_whose_residuals_stopped_falling_with_stationary_coefficients() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let e = env_one_euler("stall_stop", "plateau");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[0].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[0].error));
        assert_eq!(stages(&e), ["0.500000 0.000000 first"]);
        assert!(!r.converged && r.convergence.status == Status::Stalled && r.convergence.rows_judged == 100, "{r:?}");
        assert!(
            r.warnings.iter().any(|w| w.starts_with("[IY-F520] unconverged: classified stalled: ") && w.ends_with("averaged over the last 60 iterations")),
            "{r:?}"
        );
        assert!(r.iterations < 400, "stopped long before the limit: {}", r.iterations);
    }

    #[test]
    fn euler_case_stopped_by_the_runner_keeps_its_verdict() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        // Target reached and settled at the decision; the rows SU2 writes afterwards (residual back at -3, CFz
        // alternating 0.2 / 0.5) would fail the case on their own.
        let mut e = env("euler_eflip", "eflip");
        e.opt.machs = vec![0.5];
        e.opt.alphas_deg = vec![0.0];
        // No decision before min_iterations: at stable_window (60) it allows one at row 60.
        e.opt.min_iterations = 60;
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[0].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[0].error));
        assert!(r.converged && r.warnings.is_empty(), "{r:?}");
        assert_converged_means_classified(&out);
        // The mock writes its 80 converged rows at once, so the first look sees all of them; the case is judged at the first row at
        // which the stop rule holds (60: `stable_window` rows, the target long reached, the classification converged), not at
        // the 80 rows of the look and not at the 100 rows SU2 has written when it ends.
        assert!(
            (r.coeffs.cn - 0.2).abs() < 1e-9 && r.iterations == 100 && r.convergence.rows_judged == 60 && r.residual_last == Some(-15.9),
            "residual_last is the residual at the judged row, not of the rows written after the stop: {r:?}"
        );
    }

    #[test]
    fn rans_case_stopped_by_the_runner_keeps_its_verdict() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        // Converged at the decision; the rows SU2 writes afterwards (CFx alternating 0.30 / 0.35) would be rejected on
        // their own and fail the cold case.
        let mut e = env_rans("rans_flip", "flip");
        e.opt.machs = vec![0.5];
        e.opt.alphas_deg = vec![0.0];
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[0].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[0].error));
        assert!(r.converged && !r.limit_cycle && (r.coeffs.ca - 0.3).abs() < 1e-9 && r.iterations == 70, "{r:?}");
        assert_converged_means_classified(&out);
    }

    #[test]
    fn force_spread_ignores_non_finite_values() {
        let v = [0.3, f64::NAN, 0.31, f64::INFINITY, 0.29, 0.3];
        assert_eq!(spread_text("CFx", v.into_iter()).unwrap(), "CFx 0.30000 (inter-quartile range 1.00e-2)");
        assert_eq!(spread_text("CFx", [f64::NAN].into_iter()), None);
    }

    #[test]
    fn rans_residual_dip_is_not_a_drop() {
        // The sample rocket at M 0.8: the residual chatters near -5.9 with a dip to -7.1 in the last row while the CFL
        // is cut; the reference is -3.65. Judged on the last row it would be 3.5 orders, i.e. converged.
        let k = StabilityKind::Pitch;
        let reference = ResidualPeak { rho: -3.65, nu: -7.96 };
        let mut rows: Vec<_> = (0..421).map(|i| (if i % 30 < 3 { -6.0 } else { -5.9 }, -9.1, 0.4366, -0.0121, 0.172)).collect();
        rows.push((-7.13, -9.95, 0.4366, -0.0121, 0.172));
        let v = rans_verdict(&hist(&rows), reference, 200, k, 18.0);
        assert!(!matches!(v, RansVerdict::Converged), "{v:?}");
        assert!(matches!(&v, RansVerdict::Stalled(m) if m.contains("residual stalled 2.3 orders")), "{v:?}");
    }

    /// The iteration a mock writes into the title of the surface file of a case directory.
    fn written_iteration(dir: &Path) -> usize {
        let vtk = std::fs::read_to_string(dir.join("surface_flow.vtk")).unwrap();
        vtk.lines().nth(1).unwrap().rsplit(' ').next().unwrap().parse().unwrap()
    }

    /// Mock `mpirun`: runs the program after its own options (`-n N --oversubscribe --bind-to none`) as a child (`PROGRAM` of the
    /// first line of the file `program` next to it, else the one it was given), and on SIGTERM aborts the job like Open MPI
    /// does: it says so, and kills the child a moment later (after the seconds in the file `lag` next to it, 0.3 by default). With
    /// a file `own_session` next to it the child is started in a session of its own, like the ranks of Open MPI 5 (PRRTE), which are
    /// not in the process group of the launcher.
    const MOCK_MPIRUN: &str = r#"#!/bin/sh
shift 5
prog=$1
[ -f "$(dirname "$0")/program" ] && prog="$(dirname "$0")/$(cat "$(dirname "$0")/program")"
shift
own=""; [ -f "$(dirname "$0")/own_session" ] && own=setsid
lag=0.3; [ -f "$(dirname "$0")/lag" ] && lag=$(cat "$(dirname "$0")/lag")
$own "$prog" "$@" &
child=$!
trap 'echo "Abort is in progress...hit ctrl-c again to forcibly terminate"; sleep '"$lag"'; kill -9 $child; exit 143' TERM
wait $child
exit $?
"#;

    /// The environment of a run on two ranks behind the mock `mpirun`.
    fn env_two_ranks(name: &str, mode: &str) -> Env {
        let mut e = env(name, mode);
        let mpirun = e.dir.join("mpirun");
        std::fs::write(&mpirun, MOCK_MPIRUN).unwrap();
        std::fs::set_permissions(&mpirun, std::fs::Permissions::from_mode(0o755)).unwrap();
        e.tools.mpi.path = Some(mpirun);
        e.opt.ranks_per_case = 2;
        e.opt.machs = vec![0.5];
        e.opt.alphas_deg = vec![0.0, 4.0];
        e.opt.iterations = 1000;
        e.opt.convergence = 1e-30;
        e
    }

    #[test]
    fn behind_an_mpi_launcher_su2_is_asked_to_finish_and_not_aborted_with_its_files_half_written() {
        // Without /proc (macOS) the process table comes from `ps`, where the mock SU2, a shell script, is not found under its
        // name below the launcher; the test needs /proc.
        if !std::path::Path::new("/proc/self").exists() {
            return;
        }
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        // The final write of the mock takes 2 s (each of the restart and the surface file in two halves with a pause of 1 s).
        // `mpirun` kills its child 0.3 s after a SIGTERM it receives: signalled, it leaves the half-written restart behind. The
        // runner signals the SU2 process alone, which finishes its files and exits, and `mpirun` returns its status.
        let e = env_two_ranks("mpi_finish", "writeslow");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        for o in &out {
            let r = o.result.as_ref().unwrap_or_else(|| panic!("{:?}", o.error));
            assert!(r.convergence.status == Status::Converged && !r.warnings.iter().any(|w| w.contains("IY-F530")), "{r:?}");
            let dir = o.spec.dir(&e.dir.join("work"));
            assert_eq!(crate::outputs::check_case_outputs(&dir, false), Ok(()));
            assert_eq!(written_iteration(&dir) + 1, History::read(&dir.join("history.csv")).unwrap().rows.len());
        }
        // (the log of the launcher has no abort)
        assert!(!std::fs::read_to_string(out[0].spec.dir(&e.dir.join("work")).join("su2.log")).unwrap().contains("Abort is in progress"));
    }

    #[test]
    fn su2_that_cannot_be_told_apart_from_its_launcher_runs_to_its_end_and_the_case_is_judged_where_it_was_decided() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        // The launcher runs a copy of the mock under another name: no process below it has the name of the SU2 executable, so
        // none can be asked to finish (a signal to the launcher would abort the job). SU2 runs on to its end; the case is judged
        // at the row of the decision, with a warning.
        let e = env_two_ranks("mpi_ran_on", "trend");
        std::fs::copy(e.dir.join("su2_mock.sh"), e.dir.join("su2_other_name.sh")).unwrap();
        std::fs::set_permissions(e.dir.join("su2_other_name.sh"), std::fs::Permissions::from_mode(0o755)).unwrap();
        std::fs::write(e.dir.join("program"), "su2_other_name.sh").unwrap();
        let mut e = e;
        e.opt.alphas_deg = vec![0.0];
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[0].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[0].error));
        assert_eq!(r.iterations, 1000, "SU2 ran to the end of its history: {r:?}");
        assert!(r.convergence.rows_judged < 1000 && r.convergence.status == Status::Converged, "{} rows judged", r.convergence.rows_judged);
        assert!(r.warnings.iter().any(|w| w.starts_with("[IY-F530]") && w.contains("ran on to iteration 1000")), "{:?}", r.warnings);
        assert_eq!(crate::outputs::check_case_outputs(&out[0].spec.dir(&e.dir.join("work")), false), Ok(()));
    }

    /// Whether `pid` is a live process (a zombie is not), from `/proc` (Linux; the tests that use it return where there is none).
    fn alive(pid: i32) -> bool {
        std::fs::read_to_string(format!("/proc/{pid}/stat")).is_ok_and(|s| s.rfind(')').and_then(|c| s.get(c + 2..c + 3)).is_some_and(|state| state != "Z"))
    }

    fn have_setsid() -> bool {
        std::process::Command::new("sh").args(["-c", "command -v setsid"]).output().is_ok_and(|o| o.status.success())
    }

    /// The pid the stubborn mock wrote down, and whether it is gone within 3 s.
    fn rank_is_gone(e: &Env) -> (i32, bool) {
        let pid: i32 = std::fs::read_to_string(e.dir.join("rank.pid")).expect("the rank wrote its pid").trim().parse().unwrap();
        for _ in 0..30 {
            if !alive(pid) {
                return (pid, true);
            }
            std::thread::sleep(Duration::from_millis(100));
        }
        (pid, false)
    }

    #[test]
    fn the_ranks_in_their_own_process_groups_do_not_outlive_a_run_that_is_ended_by_force() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        if !have_setsid() || !std::path::Path::new("/proc/self").exists() {
            return;
        }
        // A rank that ignores SIGTERM, started by a launcher (the mock `mpirun`) in a session of its own, as PRRTE starts the ranks of
        // Open MPI 5, and a launcher that takes 5 s over the abort it starts on SIGTERM. The runner kills the launcher's process group
        // 0.2 to 0.5 s after it signalled it; the rank is not in that group and has to be found and killed by itself.
        let stubborn = |name: &str| {
            let mut e = env_two_ranks(name, "stubborn");
            std::fs::write(e.dir.join("own_session"), "").unwrap();
            std::fs::write(e.dir.join("lag"), "5").unwrap();
            e.opt.alphas_deg = vec![0.0];
            e
        };
        // 1. SU2 is asked to finish by the stop rule and does not exit within the wait.
        FINISH_GRACE_TEST_MS.store(1500, Ordering::SeqCst);
        let e = stubborn("kill_grace");
        let out = run_all(&e.setup(), &|_| {});
        FINISH_GRACE_TEST_MS.store(0, Ordering::SeqCst);
        let out = out.unwrap();
        let (pid, gone) = rank_is_gone(&e);
        assert!(gone, "the rank {pid} outlived the run that killed its launcher");
        // (the files the stubborn rank wrote were whole, so the case is kept, with the kill said in a warning)
        if let Some(r) = &out[0].result {
            assert!(r.warnings.iter().any(|w| w.starts_with("[IY-F531] SU2 was killed")), "{:?}", r.warnings);
        }
        // 2. The time limit comes, and the SU2 processes cannot be told apart from the launcher (another executable name): nothing can
        // be asked to finish, the run is ended by force.
        let mut e = stubborn("kill_deadline");
        std::fs::copy(e.dir.join("su2_mock.sh"), e.dir.join("su2_other_name.sh")).unwrap();
        std::fs::set_permissions(e.dir.join("su2_other_name.sh"), std::fs::Permissions::from_mode(0o755)).unwrap();
        std::fs::write(e.dir.join("program"), "su2_other_name.sh").unwrap();
        e.opt.timeout_minutes = 0.02;
        run_all(&e.setup(), &|_| {}).unwrap();
        let (pid, gone) = rank_is_gone(&e);
        assert!(gone, "the rank {pid} outlived the time limit");
        // 3. The run is interrupted (Ctrl-C).
        let e = stubborn("kill_cancel");
        let canceller = std::thread::spawn(|| {
            std::thread::sleep(Duration::from_millis(2500));
            CANCEL.store(true, Ordering::SeqCst);
        });
        let err = run_all(&e.setup(), &|_| {}).unwrap_err();
        canceller.join().unwrap();
        CANCEL.store(false, Ordering::SeqCst);
        assert!(err.to_string().contains("[IY-F111]"), "{err:#}");
        let (pid, gone) = rank_is_gone(&e);
        assert!(gone, "the rank {pid} outlived the interrupted run");
    }

    #[test]
    fn what_is_left_below_a_launcher_that_has_died_is_found_beforehand_and_killed_by_name_number_and_start_time() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        if !have_setsid() || !std::path::Path::new("/proc/self").exists() {
            return;
        }
        let dir = TempDir::new("runner_below");
        std::fs::create_dir_all(&dir).unwrap();
        // A launcher with a rank that lives in a session of its own; the launcher itself is killed, as the runner does on
        // `StopAction::Now` once the launcher has aborted the job, or in `Group::kill`.
        let rank = format!("echo $$ > {}/rank.pid; while :; do sleep 0.2; done", dir.display());
        let mut cmd = std::process::Command::new("sh");
        cmd.args(["-c", &format!("setsid sh -c '{rank}' & wait")]).stdin(Stdio::null()).stdout(Stdio::null()).stderr(Stdio::null());
        sys::own_group(&mut cmd);
        let mut g = Group { child: cmd.spawn().unwrap(), exe: "sh".into(), single: false };
        let pidfile = dir.join("rank.pid");
        for _ in 0..50 {
            if pidfile.exists() && !g.below().is_empty() {
                break;
            }
            std::thread::sleep(Duration::from_millis(100));
        }
        let pid: i32 = std::fs::read_to_string(&pidfile).unwrap().trim().parse().unwrap();
        let below = g.below();
        let rank_entry = below.iter().find(|p| p.0 == pid && p.2 == "sh").unwrap_or_else(|| panic!("{below:?} does not hold the rank {pid}")).clone();
        assert!(!rank_entry.3.is_empty(), "the process table gives the start time: {rank_entry:?}");
        // The group signal reaches the launcher only; the rank is in a session of its own.
        let launcher = g.child.id() as i32;
        g.signal_group(sys::SIGKILL);
        let _ = g.child.wait();
        assert!(alive(pid), "the rank outlives its launcher");
        // The processes found below the launcher beforehand are killed, and name, number and start time guard each other: an entry
        // that names the pid of the rank as another program, or with another start time, kills nothing (nor does the reaped launcher,
        // under a name that no program has).
        let other_name = (pid, 1, "not_a_shell".to_string(), rank_entry.3.clone());
        let other_start = (pid, 1, "sh".to_string(), format!("{}0", rank_entry.3));
        Group::kill_left(&[other_name, other_start, (launcher, 1, "no_program_has_this_name".to_string(), String::new())]);
        std::thread::sleep(Duration::from_millis(300));
        assert!(alive(pid), "a process that has another name or another start time than the listed one is left alone");
        Group::kill_left(&below);
        for _ in 0..30 {
            if !alive(pid) {
                break;
            }
            std::thread::sleep(Duration::from_millis(100));
        }
        assert!(!alive(pid), "the rank {pid} was not killed");
    }

    #[test]
    fn a_rank_started_after_the_first_note_is_found_by_the_second_and_killed_with_the_launcher() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        if !have_setsid() || !std::path::Path::new("/proc/self").exists() {
            return;
        }
        let dir = TempDir::new("runner_second_note");
        std::fs::create_dir_all(&dir).unwrap();
        // A launcher that ignores SIGTERM (it stays until the SIGKILL of the group) and starts one rank at once and a second one
        // 1.5 s later, each in a session of its own. `Group::kill` notes the processes before the SIGTERM (the first rank, and the
        // second only on a machine so slow that it is up by then), waits 3 s (the second rank starts in between) and notes again
        // before the SIGKILL.
        let rank = |n: u32| format!("echo $$ > {}/rank{n}.pid; while :; do sleep 0.2; done", dir.display());
        let script = format!("trap '' TERM; setsid sh -c '{}' & sleep 1.5; setsid sh -c '{}' & wait", rank(1), rank(2));
        let mut cmd = std::process::Command::new("sh");
        cmd.args(["-c", &script]).stdin(Stdio::null()).stdout(Stdio::null()).stderr(Stdio::null());
        sys::own_group(&mut cmd);
        let mut g = Group { child: cmd.spawn().unwrap(), exe: "sh".into(), single: false };
        for _ in 0..50 {
            if dir.join("rank1.pid").exists() {
                break;
            }
            std::thread::sleep(Duration::from_millis(20));
        }
        g.kill(Duration::from_millis(3000));
        let pid = |n: u32| -> i32 { std::fs::read_to_string(dir.join(format!("rank{n}.pid"))).expect("the rank wrote its pid").trim().parse().unwrap() };
        for n in [1, 2] {
            let p = pid(n);
            for _ in 0..30 {
                if !alive(p) {
                    break;
                }
                std::thread::sleep(Duration::from_millis(100));
            }
            assert!(!alive(p), "rank {n} (pid {p}) outlived the launcher");
        }
    }

    #[test]
    fn a_file_that_was_cut_is_an_error_of_the_case_and_not_data() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        for (mode, code, file) in
            [("cutrestart", "IY-F124", "restart.dat"), ("cutvtk", "IY-F125", "surface_flow.vtk"), ("cutcsv", "IY-F125", "surface_flow.csv")]
        {
            let e = env(&format!("cut_{mode}"), mode);
            let out = run_all(&e.setup(), &|_| {}).unwrap();
            assert!(out.iter().all(|o| o.result.is_none()), "{mode}");
            let msg = out[0].error.as_ref().unwrap();
            assert!(msg.starts_with(&format!("[{code}] {file} is incomplete")), "{mode}: {msg}");
            // no result, so the table builder bridges it; the record says why
            let rec = crate::case::read_failed(&out[0].spec.dir(&e.dir.join("work"))).unwrap();
            assert!(rec.error.starts_with(&format!("[{code}]")), "{mode}: {}", rec.error);
            assert!(failure_summary(&out)[0].starts_with(&format!("error[{code}]: aero.cfd: case")), "{mode}");
        }
        // The same run with whole files: all converged.
        let e = env("cut_none", "ok");
        assert!(run_all(&e.setup(), &|_| {}).unwrap().iter().all(|o| o.result.is_some()));
    }

    #[test]
    fn after_a_stop_every_output_file_has_to_be_there_and_a_bad_exit_status_is_reported() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let early = |name: &str, mode: &str| {
            let mut e = env(name, mode);
            e.opt.machs = vec![0.5];
            e.opt.alphas_deg = vec![0.0];
            e.opt.iterations = 1000;
            e.opt.convergence = 1e-30; // only the early stop ends the run
            e
        };
        // SU2's final write loses the surface table (between the deletion of the old file and the creation of the new one): the
        // run was stopped, so every file is required, and the case fails on the missing one.
        let e = early("lostcsv", "lostcsv");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let msg = out[0].error.as_ref().unwrap_or_else(|| panic!("{:?}", out[0].result));
        assert!(msg.starts_with("[IY-F125] surface_flow.csv is missing"), "{msg}");
        // SU2 exits with 3 after it was asked to finish, its files whole: the case is kept, with the status in a warning.
        let e = early("badexit", "badexit");
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[0].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[0].error));
        assert!(r.warnings.iter().any(|w| w.starts_with("[IY-F531] SU2 exited with") && w.contains("3") && w.contains("asked to finish")), "{:?}", r.warnings);
        // A run that ended by itself, files missing or not, is not required to have them (the callers that need one ask for it).
        let e = env("lostcsv_own", "ok");
        assert!(run_all(&e.setup(), &|_| {}).unwrap().iter().all(|o| o.result.is_some()));
    }

    #[test]
    fn a_finished_case_whose_restart_file_is_cut_is_solved_again_and_not_reused() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let mut e = env("cut_cached", "ok");
        e.opt.machs = vec![0.5];
        e.opt.alphas_deg = vec![0.0, 4.0];
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        assert!(out.iter().all(|o| o.result.is_some()) && e.calls().len() == 2);
        // A run that was interrupted leaves a result and a restart file that was cut (written by a run of an earlier version).
        let dir = out[0].spec.dir(&e.dir.join("work"));
        let whole = restart_file_of_mock();
        std::fs::write(dir.join("restart.dat"), &whole[..whole.len() - 5]).unwrap();
        let again = run_all(&e.setup(), &|_| {}).unwrap();
        assert!(!again[0].cached && again[1].cached, "the case with the cut restart is solved again, the other is reused");
        assert_eq!(e.calls().len(), 3);
        // A whole restart file does not make a case run again.
        std::fs::write(dir.join("restart.dat"), &whole).unwrap();
        assert!(run_all(&e.setup(), &|_| {}).unwrap().iter().all(|o| o.cached) && e.calls().len() == 3);
    }

    /// The restart file the mocks write (one variable, two points).
    fn restart_file_of_mock() -> Vec<u8> {
        let mut b = Vec::new();
        for v in [crate::outputs::RESTART_MAGIC, 1, 2, 0, 0] {
            b.extend_from_slice(&v.to_le_bytes());
        }
        let mut name = b"Density".to_vec();
        name.resize(33, 0);
        b.extend(name);
        b.extend([0u8; 16]);
        b
    }

    #[test]
    fn the_deadline_asks_su2_to_finish_too_and_the_case_keeps_whole_files() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        // 0.6 s of the 6 s the mock needs; its SIGTERM handling is the one of an early stop. The case ends at the timeout, is
        // classified, and is kept; its files are whole.
        let mut e = env("timeout_finish", "trendlimit");
        e.opt.machs = vec![0.5];
        e.opt.alphas_deg = vec![0.0];
        e.opt.iterations = 1000;
        e.opt.convergence = 1e-30;
        e.opt.timeout_minutes = 0.01;
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[0].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[0].error));
        assert!(!r.converged && r.iterations < 1000, "{r:?}");
        assert!(r.warnings.iter().any(|w| w.starts_with("[IY-F529]") && w.contains("(timeout)")), "{:?}", r.warnings);
        let dir = out[0].spec.dir(&e.dir.join("work"));
        assert_eq!(crate::outputs::check_case_outputs(&dir, false), Ok(()));
        assert_eq!(written_iteration(&dir) + 1, History::read(&dir.join("history.csv")).unwrap().rows.len());
    }

    #[test]
    fn the_su2_processes_of_a_run_are_found_by_name_below_the_launcher_and_the_launcher_is_never_one_of_them() {
        // (pid, parent, name, start time)
        let table: Vec<Proc> =
            [(1, 0, "systemd"), (100, 1, "bash"), (200, 100, "mpirun"), (201, 200, "SU2_CFD"), (202, 200, "SU2_CFD"), (203, 201, "sleep"), (300, 1, "SU2_CFD")]
                .iter()
                .map(|(p, q, n)| (*p, *q, n.to_string(), "7".to_string()))
                .collect();
        // the ranks below mpirun; the SU2_CFD of another job is not one of them
        assert_eq!(su2_processes(&table, 200, "SU2_CFD", false), vec![201, 202]);
        // a single process is SU2 itself, found by name or, if no name matches, taken as it is
        assert_eq!(su2_processes(&table, 300, "SU2_CFD", true), vec![300]);
        assert_eq!(su2_processes(&table, 100, "other", true), vec![100]);
        // behind a launcher without a match nothing is signalled
        assert_eq!(su2_processes(&table, 200, "other", false), Vec::<i32>::new());
        assert_eq!(su2_processes(&[], 200, "SU2_CFD", false), Vec::<i32>::new());
        // names as the system keeps them: Linux truncates to 15 characters, macOS gives the path
        assert!(same_executable("SU2_CFD", "SU2_CFD") && same_executable("/opt/su2/bin/SU2_CFD", "SU2_CFD"));
        assert!(same_executable("SU2_CFD_really_", "SU2_CFD_really_long_name") && !same_executable("SU2_CFD_really", "SU2_CFD_really_long_name"));
        assert!(!same_executable("SU2_DEF", "SU2_CFD") && !same_executable("mpirun", "SU2_CFD"));
        // the lines of /proc/<pid>/stat and of ps
        // (field 22, the start time, is the 20th after the name)
        let tail = "S 200 200 100 0 -1 4194304 1 0 0 0 0 0 0 0 20 0 1 0 38724723 18210816 1866";
        assert_eq!(parse_stat(201, &format!("201 (SU2_CFD) {tail}")), Some((201, 200, "SU2_CFD".to_string(), "38724723".to_string())));
        assert_eq!(parse_stat(7, &format!("7 (a (b) c) {tail}")), Some((7, 200, "a (b) c".to_string(), "38724723".to_string())));
        assert_eq!(
            parse_stat(7, "7 (short) R 6 1 1 0 -1 0"),
            Some((7, 6, "short".to_string(), String::new())),
            "a line without the start time is still a process"
        );
        assert_eq!(parse_stat(7, "garbage"), None);
        assert_eq!(
            parse_ps(
                "  201   200 Sun Oct 18 02:35:11 2026 /opt/su2/bin/SU2_CFD\n  1 0 Tue Oct 13 17:24:10 2026 launchd\nbad line\n  5 1 Sun Oct 18 02:35:11 2026\n"
            ),
            vec![
                (201, 200, "/opt/su2/bin/SU2_CFD".to_string(), "Sun Oct 18 02:35:11 2026".to_string()),
                (1, 0, "launchd".to_string(), "Tue Oct 13 17:24:10 2026".to_string())
            ]
        );
        // the process table of the system lists this process under its parent
        let me = std::process::id() as i32;
        assert!(sys::process_table().iter().any(|t| t.0 == me), "this process is in the table");
    }

    #[test]
    fn rans_early_stop_asks_su2_to_finish_and_ends_with_the_files_of_its_last_row() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let mut e = env_rans("rans_slow", "slow");
        e.opt.machs = vec![0.5];
        e.opt.alphas_deg = vec![0.0];
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[0].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[0].error));
        assert!(r.converged);
        let dir = out[0].spec.dir(&e.dir.join("work"));
        // Stopped early (400 rows available). SU2 8.3 ends a run it is sent SIGTERM in by writing every file anew after the next
        // iteration, and exiting: the files are those of its last history row, whole (the case would have failed on them
        // otherwise), and the case is judged at the row of the decision, before them.
        let rows = History::read(&dir.join("history.csv")).unwrap().rows.len();
        assert!(rows < 400, "{rows}");
        let written = written_iteration(&dir);
        assert_eq!(written + 1, rows, "the surface file is of the last row");
        assert!(r.convergence.rows_judged > e.opt.min_iterations && r.convergence.rows_judged < rows, "{} judged of {rows}", r.convergence.rows_judged);
        assert_eq!(crate::outputs::check_case_outputs(&dir, false), Ok(()));
    }

    #[test]
    fn euler_early_stop_hands_the_restart_file_of_the_last_row_to_the_warm_successor() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let mut e = env("euler_slow", "slow");
        e.opt.machs = vec![0.5];
        e.opt.alphas_deg = vec![0.0, 4.0];
        e.opt.iterations = 1000;
        e.opt.convergence = 1e-30; // only the early stop ends the runs
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        for o in &out {
            let r = o.result.as_ref().unwrap_or_else(|| panic!("{:?}", o.error));
            assert!(!r.converged && r.iterations < 1000 && r.convergence.status == Status::Converged, "{r:?}");
        }
        assert_converged_means_classified(&out);
        // The successor started from the restart file of the last history row of the predecessor, which SU2 wrote on its way out
        // (the whole file: the successor's case is what reads it).
        let sols = std::fs::read_to_string(e.dir.join("solutions")).unwrap();
        let line = sols.lines().find(|l| l.starts_with("0.500000 4.000000 ")).unwrap_or_else(|| panic!("{sols}"));
        assert!(line.contains(" ../m0.500_a00.00/restart.dat "), "{line}");
        let it: usize = line.rsplit(' ').next().unwrap().parse().unwrap();
        let first = &out[0];
        let rows = History::read(&first.spec.dir(&e.dir.join("work")).join("history.csv")).unwrap().rows.len();
        assert_eq!(it + 1, rows, "{line}");
        assert!(first.result.as_ref().unwrap().convergence.rows_judged < rows);
        assert!(out[1].warm);
        // Each early-stopped case keeps the surface file of its last row.
        for o in &out {
            let dir = o.spec.dir(&e.dir.join("work"));
            assert_eq!(written_iteration(&dir) + 1, History::read(&dir.join("history.csv")).unwrap().rows.len());
            assert_eq!(crate::outputs::check_case_outputs(&dir, false), Ok(()));
        }
    }

    #[test]
    fn rans_startup_divergence_is_retried_conservatively_then_fails() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let stages = |e: &Env| std::fs::read_to_string(e.dir.join("stages")).unwrap_or_default();
        for mode in ["sdiverge", "sabort"] {
            let mut e = env_rans(&format!("rans_{mode}"), mode);
            e.opt.machs = vec![2.0];
            e.opt.alphas_deg = vec![0.0, 4.0];
            let out = run_all(&e.setup(), &|_| {}).unwrap();
            let r = out[0].result.as_ref().unwrap_or_else(|| panic!("{mode}: {:?} {}", out[0].error, stages(&e)));
            assert!(r.converged, "{mode}: {r:?}");
            assert!(
                r.warnings
                    .iter()
                    .any(|w| w.contains("first-order startup diverged") && w.contains("capped at 20 instead of 200 (the SA equation stays at 0.2")),
                "{mode}: {r:?}"
            );
            // startup, startup again (conservative), then the second-order stage with the conservative settings
            let st = stages(&e);
            let a0: Vec<&str> = st.lines().filter(|l| l.starts_with("2.000000 0.000000")).collect();
            assert_eq!(
                a0,
                ["2.000000 0.000000 history_startup cons=0", "2.000000 0.000000 history_startup cons=1", "2.000000 0.000000 history cons=1"],
                "{mode}"
            );
            assert!(out[1].warm && out[1].result.as_ref().unwrap().converged);
        }
        let mut e = env_rans("rans_sdiverge2", "sdiverge2");
        e.opt.machs = vec![2.0];
        e.opt.alphas_deg = vec![0.0];
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let msg = out[0].error.as_ref().unwrap();
        assert!(msg.contains("first-order startup diverged twice") && msg.contains("SA residual rose"), "{msg}");
        assert_eq!(stages(&e).lines().count(), 2);
    }

    #[test]
    fn euler_runs_past_the_target_until_the_coefficient_trend_has_settled() {
        let _g = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        // CFz still falls by 3e-5 per iteration (0.2 % of the force scale over 20 iterations) when the residual
        // reaches the 1e-6 target at row 200, and is flat from row 300: the case runs on and is accepted once the
        // trend has settled. The rows are few so that the runner, which looks at the history once a second, stops the
        // mock well before its last row even on a machine on which the mock writes rows quickly.
        let mut e = env("euler_trend", "trend");
        e.opt.machs = vec![0.8];
        e.opt.alphas_deg = vec![0.0, 4.0];
        e.opt.alpha_mode = AlphaMode::Single;
        e.opt.iterations = 1000;
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[1].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[1].error));
        assert!(r.converged && r.warnings.is_empty(), "{r:?}");
        assert_converged_means_classified(&out);
        assert!(r.iterations > 300 && r.iterations < 1000, "{}", r.iterations);
        assert!((r.coeffs.cn - 0.2).abs() < 1e-6, "{}", r.coeffs.cn);
        let _ = std::fs::remove_dir_all(&e.dir);
        // Still trending at the iteration limit: accepted with the residual target reached, but not converged, with
        // a warning.
        let mut e = env("euler_trendlimit", "trendlimit");
        e.opt.machs = vec![0.8];
        e.opt.alphas_deg = vec![0.0, 4.0];
        e.opt.alpha_mode = AlphaMode::Single;
        e.opt.iterations = 400;
        let out = run_all(&e.setup(), &|_| {}).unwrap();
        let r = out[1].result.as_ref().unwrap_or_else(|| panic!("{:?}", out[1].error));
        assert!(!r.converged && r.iterations == 400, "{r:?}");
        assert!(r.warnings.iter().any(|w| w.contains("still trend") && w.contains("averaged over the last 100 iterations")), "{r:?}");
        // Not settled: the window average (rows 300..399, CFz = 0.2 + 3e-5 (600 - i)), not the last row (0.20603).
        assert!((r.coeffs.cn - (0.2 + 3e-5 * 250.5)).abs() < 1e-6, "{}", r.coeffs.cn);
        let _ = std::fs::remove_dir_all(&e.dir);
    }
}
