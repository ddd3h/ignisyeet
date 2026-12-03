// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! The formulation a RANS restart file was written in.
//!
//! A restart file holds the conservative variables in the units of the run that wrote it, and SU2 reads it unscaled. A restart
//! written under `REF_DIMENSIONALIZATION= DIMENSIONAL` and read under `FREESTREAM_PRESS_EQ_ONE` (or the reverse) is garbage that
//! SU2 accepts without a word. The field names in the file do not tell the two apart, so the runner records the formulation in
//! a small file next to every RANS restart file it creates (`<restart file>.formulation`, holding the value of
//! `REF_DIMENSIONALIZATION`):
//!
//! * the record is written before the SU2 stage that writes the restart file starts (SU2 writes a restart file every
//!   `OUTPUT_WRT_FREQ` iterations, so a run that is interrupted has a restart file with its record);
//! * a record is removed with its restart file whenever the runner removes one ([`remove_restart`]), and the records of an
//!   earlier run are removed when a case starts ([`clear`]: the restart files of that run are removed there as well). A record
//!   of an earlier run is thus gone before the case writes its own, whichever stage ends the case first;
//! * a restart file seeds a case only when [`check`] accepts it. A restart file without a record is read as `DIMENSIONAL`: an
//!   SI run (`nondimensional = false`, `scheme = "jst"`, Euler) reads a work directory without records as it reads one with
//!   them, a non-dimensional run (the RANS default) rejects the file.
//!
//! The input hash of a case holds the SU2 text, which names the formulation, so a `done.json` of the other formulation is not
//! accepted on resume either. The records protect the restart files, which the hash does not see. What they catch: a case
//! directory that was copied or put together from runs of both formulations with the records beside the restart files, and,
//! in a non-dimensional run, a restart file with no record. What they do not catch: a restart file that was replaced while its
//! old record stayed, and a restart file with no record placed in a directory of an SI run, which is read as SI units. The
//! record names the formulation of the run that wrote the file; it does not look into the file.

use crate::config::{CfdOptions, REF_DIMENSIONAL};
use crate::su2cfg::STARTUP_RESTART;
use std::path::{Path, PathBuf};

/// Suffix added to the file name of a restart file to name its record.
pub const RECORD_SUFFIX: &str = ".formulation";

/// The restart file of the second-order stage of a case.
const FINAL_RESTART: &str = "restart.dat";

/// The record of the restart file `restart`: the same path with [`RECORD_SUFFIX`] added.
pub fn record_path(restart: &Path) -> PathBuf {
    let mut name = restart.file_name().unwrap_or_default().to_os_string();
    name.push(RECORD_SUFFIX);
    restart.with_file_name(name)
}

/// Writes the record of `restart` for the case `opt`: the `REF_DIMENSIONALIZATION` its SU2 file names.
pub fn write_record(restart: &Path, opt: &CfdOptions) -> std::io::Result<()> {
    std::fs::write(record_path(restart), format!("{}\n", opt.ref_dimensionalization()))
}

/// The formulation recorded for `restart`; `None` when there is no record.
pub fn read_record(restart: &Path) -> Option<String> {
    match std::fs::read_to_string(record_path(restart)) {
        Ok(text) => Some(text.trim().to_string()),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => None,
        // A record that cannot be read is a record that cannot be trusted: it names no formulation.
        Err(_) => Some(String::new()),
    }
}

/// Whether the restart file `restart` may seed a case solved in the formulation of `opt`. `Err` names why not.
pub fn check(restart: &Path, opt: &CfdOptions) -> Result<(), String> {
    let want = opt.ref_dimensionalization();
    match read_record(restart) {
        Some(r) if r == want => Ok(()),
        Some(r) if r.is_empty() => Err(format!("its record of the formulation is unreadable and this case uses {want}")),
        Some(r) => Err(format!("it was written with REF_DIMENSIONALIZATION {r} and this case uses {want}")),
        None if want == REF_DIMENSIONAL => Ok(()),
        None => Err(format!("it has no record of its formulation, which means {REF_DIMENSIONAL}, and this case uses {want}")),
    }
}

/// Removes the restart file and its record.
pub fn remove_restart(restart: &Path) {
    let _ = std::fs::remove_file(restart);
    let _ = std::fs::remove_file(record_path(restart));
}

/// Removes the records of the two restart files of the case directory `dir` (when a case starts).
pub fn clear(dir: &Path) {
    for f in [FINAL_RESTART, STARTUP_RESTART] {
        let _ = std::fs::remove_file(record_path(&dir.join(f)));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::FlowModel;
    use crate::test_tmp::TempDir;

    fn rans(nondimensional: bool) -> CfdOptions {
        CfdOptions { nondimensional: Some(nondimensional), ..CfdOptions::rans() }
    }

    #[test]
    fn the_record_is_written_next_to_the_restart_file_read_back_and_compared() {
        let dir = TempDir::new("formulation_record");
        let restart = dir.join("restart.dat");
        assert_eq!(record_path(&restart), dir.join("restart.dat.formulation"));
        assert_eq!(record_path(&dir.join("restart_startup.dat")), dir.join("restart_startup.dat.formulation"));
        assert_eq!(read_record(&restart), None);
        write_record(&restart, &rans(true)).unwrap();
        assert_eq!(read_record(&restart).as_deref(), Some("FREESTREAM_PRESS_EQ_ONE"));
        assert_eq!(std::fs::read_to_string(dir.join("restart.dat.formulation")).unwrap(), "FREESTREAM_PRESS_EQ_ONE\n");
        assert!(check(&restart, &rans(true)).is_ok());
        let e = check(&restart, &rans(false)).unwrap_err();
        assert!(e.contains("FREESTREAM_PRESS_EQ_ONE") && e.contains("DIMENSIONAL"), "{e}");
        write_record(&restart, &rans(false)).unwrap();
        assert_eq!(read_record(&restart).as_deref(), Some("DIMENSIONAL"));
        assert!(check(&restart, &rans(false)).is_ok());
        let e = check(&restart, &rans(true)).unwrap_err();
        assert!(e.contains("written with REF_DIMENSIONALIZATION DIMENSIONAL") && e.contains("FREESTREAM_PRESS_EQ_ONE"), "{e}");
    }

    #[test]
    fn a_restart_file_without_a_record_is_dimensional() {
        let dir = TempDir::new("formulation_none");
        let restart = dir.join("restart.dat");
        // A work directory without records: an SI run reads the file, a non-dimensional run rejects it.
        assert!(check(&restart, &rans(false)).is_ok());
        let e = check(&restart, &rans(true)).unwrap_err();
        assert!(e.contains("no record") && e.contains("DIMENSIONAL") && e.contains("FREESTREAM_PRESS_EQ_ONE"), "{e}");
        // The RANS default is the non-dimensional formulation: it rejects the file as the written-out `true` does, and
        // `scheme = "jst"` (SI units when the key is left out) reads it.
        let e = check(&restart, &CfdOptions::rans()).unwrap_err();
        assert!(e.contains("no record") && e.contains("FREESTREAM_PRESS_EQ_ONE"), "{e}");
        assert!(check(&restart, &CfdOptions { scheme: crate::config::Scheme::Jst, ..CfdOptions::rans() }).is_ok());
    }

    #[test]
    fn an_unreadable_or_foreign_record_is_rejected_by_both_formulations() {
        let dir = TempDir::new("formulation_garbage");
        let restart = dir.join("restart.dat");
        for text in ["", "\n", "SOMETHING_ELSE\n", "dimensional\n"] {
            std::fs::write(dir.join("restart.dat.formulation"), text).unwrap();
            assert!(check(&restart, &rans(false)).is_err() && check(&restart, &rans(true)).is_err(), "{text:?}");
        }
    }

    #[test]
    fn euler_is_always_dimensional() {
        let dir = TempDir::new("formulation_euler");
        let restart = dir.join("restart.dat");
        let euler = CfdOptions { model: FlowModel::Euler, ..Default::default() };
        assert_eq!(euler.ref_dimensionalization(), REF_DIMENSIONAL);
        write_record(&restart, &euler).unwrap();
        assert_eq!(read_record(&restart).as_deref(), Some("DIMENSIONAL"));
    }

    #[test]
    fn removing_a_restart_file_removes_its_record_and_clear_removes_both_records() {
        let dir = TempDir::new("formulation_remove");
        for f in ["restart.dat", "restart_startup.dat"] {
            std::fs::write(dir.join(f), "x").unwrap();
            write_record(&dir.join(f), &rans(true)).unwrap();
        }
        remove_restart(&dir.join("restart.dat"));
        assert!(!dir.join("restart.dat").exists() && !dir.join("restart.dat.formulation").exists());
        assert!(dir.join("restart_startup.dat").exists() && dir.join("restart_startup.dat.formulation").exists());
        write_record(&dir.join("restart.dat"), &rans(true)).unwrap();
        clear(&dir);
        assert!(!dir.join("restart.dat.formulation").exists() && !dir.join("restart_startup.dat.formulation").exists());
        // The restart file itself is not touched by clear.
        assert!(dir.join("restart_startup.dat").exists());
    }
}
