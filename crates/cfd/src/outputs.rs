// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Completeness of the files SU2 leaves in a case directory: the binary restart (`restart.dat`), the surface file
//! (`surface_flow.vtk`, legacy ASCII VTK) and its table (`surface_flow.csv`).
//!
//! A file that SU2 was stopped in the middle of writing is shorter than it should be, and nothing in it says so: the next case
//! reads a cut restart as a start or fails on it, and a cut surface file gives a wrong wall distribution. Each file carries the
//! count of what follows, so a cut file is found without a second copy:
//!
//! * **Restart** (SU2 8.3.0, `CSU2BinaryFileWriter::WriteData`): five 32-bit integers (the magic number 535532, the number of
//!   variables `nVar`, the number of points `nPoint`, two zeros), `nVar` names of 33 bytes, then `nVar * nPoint` doubles. The size
//!   is `20 + 33 nVar + 8 nVar nPoint` bytes, exactly; SU2 deletes the old file and creates a new one for each write, so a write
//!   that was cut leaves a shorter one.
//! * **Surface VTK** (`CParaviewFileWriter::WriteData`): `POINTS n`, three coordinates per point, `CELLS m k` with `k` numbers of
//!   connectivity, `CELL_TYPES m`, `POINT_DATA n`, then a `SCALARS` section with `n` values or a `VECTORS` section with `3 n`
//!   values for each field. The file has no trailer: its last section ends where its data end, so a cut inside any section is
//!   found by the count of that section, a cut between two sections is not.
//! * **Surface CSV** (`CCSVFileWriter`): a header and one row per surface point, as many as the VTK has, every row ending with a
//!   newline and having as many fields as the header.
//!
//! **What the checks cannot see.** The restart is written collectively with MPI-IO: every rank writes its part at its own offset
//! of the file. A write that was killed can leave a file of the full size with a part that was never written (zeros), and the size
//! check passes it; likewise a VTK cut exactly between two sections. The protection against that is not the check but the way
//! SU2 is stopped: the runner waits for SU2 to exit by itself and never kills it while it writes (`runner::solve`); a kill after the
//! wait ran out is reported (IY-F531) and its files are to be trusted no more than the check can tell. A file that is missing is
//! an error after a stop (`required`), because SU2's final write creates all three.

use std::io::Read;
use std::path::Path;

/// The first of the five integers of the header of an SU2 binary restart.
pub const RESTART_MAGIC: i32 = 535_532;
/// Bytes of the name of a variable in the header of a restart (`CGNS_STRING_SIZE`).
const NAME_BYTES: u64 = 33;
/// Bytes of the five integers in front of the names.
const HEADER_BYTES: u64 = 20;

/// Why the restart file `path` is not a complete SU2 binary restart, `None` when it is (or when it is not there: see the
/// callers). The size is checked against the one the header gives.
pub fn restart_incomplete(path: &Path) -> Option<String> {
    let size = match std::fs::metadata(path) {
        Ok(m) => m.len(),
        Err(e) => return Some(format!("cannot be read ({e})")),
    };
    let mut head = [0u8; HEADER_BYTES as usize];
    let read = std::fs::File::open(path).and_then(|mut f| f.read_exact(&mut head));
    if read.is_err() {
        return Some(format!("{size} bytes, less than its header of {HEADER_BYTES}"));
    }
    let int = |k: usize| i32::from_le_bytes([head[4 * k], head[4 * k + 1], head[4 * k + 2], head[4 * k + 3]]);
    let (magic, n_var, n_point) = (int(0), int(1), int(2));
    if magic != RESTART_MAGIC {
        return Some(format!("not a binary SU2 restart (the first number is {magic}, not {RESTART_MAGIC})"));
    }
    if !(1..=4096).contains(&n_var) || n_point < 1 {
        return Some(format!("the header gives {n_var} variables at {n_point} points"));
    }
    let expected = HEADER_BYTES + NAME_BYTES * n_var as u64 + 8 * n_var as u64 * n_point as u64;
    match size.cmp(&expected) {
        std::cmp::Ordering::Equal => None,
        std::cmp::Ordering::Less => Some(format!("{size} bytes of the {expected} that {n_var} variables at {n_point} points take: cut")),
        std::cmp::Ordering::Greater => Some(format!("{size} bytes, more than the {expected} that {n_var} variables at {n_point} points take")),
    }
}

/// The number of points of the legacy ASCII VTK file `text` when all of it is there, else why it is not: every count it
/// announces (points, cells, cell types, and the values of each field) is checked against what the file holds.
pub fn surface_vtk_points(text: &str) -> Result<usize, String> {
    let mut lines = text.lines();
    if !lines.next().is_some_and(|l| l.starts_with("# vtk")) {
        return Err("not a legacy VTK file".into());
    }
    // vtk output / ASCII / DATASET
    for _ in 0..3 {
        lines.next();
    }
    let mut next = || lines.by_ref().find(|l| !l.trim().is_empty());
    let number = |s: Option<&str>| s.and_then(|t| t.trim().parse::<usize>().ok());
    let count = |l: &str| l.split_whitespace().count();
    let header = |l: Option<&str>, key: &str| -> Result<Vec<usize>, String> {
        let l = l.ok_or_else(|| format!("ends before {key}"))?;
        let mut t = l.split_whitespace();
        if t.next() != Some(key) {
            return Err(format!("expected {key}, found \"{}\"", l.chars().take(30).collect::<String>()));
        }
        Ok(t.filter_map(|x| number(Some(x))).collect())
    };
    let n = *header(next(), "POINTS")?.first().ok_or("POINTS has no count")?;
    let data = next().ok_or("ends before the coordinates")?;
    if count(data) != 3 * n {
        return Err(format!("{} of the {} coordinates of the {n} points", count(data), 3 * n));
    }
    let cells = header(next(), "CELLS")?;
    let (m, k) = (*cells.first().ok_or("CELLS has no count")?, *cells.get(1).ok_or("CELLS has no size")?);
    let data = next().ok_or("ends before the connectivity")?;
    if count(data) != k {
        return Err(format!("{} of the {k} numbers of the connectivity", count(data)));
    }
    if header(next(), "CELL_TYPES")?.first() != Some(&m) {
        return Err("CELL_TYPES does not match CELLS".into());
    }
    let data = next().ok_or("ends before the cell types")?;
    if count(data) != m {
        return Err(format!("{} of the {m} cell types", count(data)));
    }
    if header(next(), "POINT_DATA")?.first() != Some(&n) {
        return Err("POINT_DATA does not match POINTS".into());
    }
    let mut fields = 0;
    while let Some(l) = next() {
        let mut t = l.split_whitespace();
        let (kind, name) = (t.next(), t.next().unwrap_or("?"));
        let need = match kind {
            Some("SCALARS") => {
                // LOOKUP_TABLE default
                next();
                n
            }
            Some("VECTORS") => 3 * n,
            _ => return Err(format!("unknown section \"{}\"", l.chars().take(30).collect::<String>())),
        };
        let data = next().ok_or_else(|| format!("ends before the values of {name}"))?;
        if count(data) != need {
            return Err(format!("{} of the {need} values of {name}", count(data)));
        }
        fields += 1;
    }
    if fields == 0 {
        return Err("has no field after POINT_DATA".into());
    }
    Ok(n)
}

/// Why the surface table `text` is not complete, `None` when it is: it has `points` rows when the count is known (the VTK of
/// the same write), every line ends with a newline and has as many fields as the header.
pub fn surface_csv_incomplete(text: &str, points: Option<usize>) -> Option<String> {
    let mut lines = text.split('\n');
    let Some(head) = lines.next().filter(|h| !h.is_empty()) else { return Some("is empty".into()) };
    if !text.ends_with('\n') {
        return Some("its last line is cut (no newline at the end)".into());
    }
    let width = head.split(',').count();
    let rows: Vec<&str> = lines.filter(|l| !l.is_empty()).collect();
    if let Some(bad) = rows.iter().position(|r| r.split(',').count() != width) {
        return Some(format!("row {} has {} fields, the header {width}", bad + 1, rows[bad].split(',').count()));
    }
    match points {
        Some(n) if rows.len() != n => Some(format!("{} rows of the {n} points of the surface", rows.len())),
        None if rows.is_empty() => Some("has no row".into()),
        _ => None,
    }
}

/// The files of the case directory `dir` that SU2 writes at its output iterations, checked: the error text (with its code) of the
/// first that is incomplete. With `required` a file that is not there is an error as well: a run that was stopped (SU2 asked to
/// finish, or killed) writes all three in its final write, so one that is missing was lost between the deletion of the old file
/// and the creation of the new one. Without it a file that is not there passes (a run that ended by itself before its first
/// output has none; the callers that need one ask for it).
pub fn check_case_outputs(dir: &Path, required: bool) -> Result<(), String> {
    check_outputs(dir, "restart.dat", required)
}

/// [`check_case_outputs`] for the restart file `restart` (`restart.dat`, or `restart_startup.dat` of a RANS startup stage).
pub fn check_outputs(dir: &Path, restart: &str, required: bool) -> Result<(), String> {
    const AFTER: &str = "SU2 was stopped while it was writing the file, or the disk is full. The case is solved again when the table is built again \
                         (`ignisyeet aero --force` if the run wrote a table)";
    let path = dir.join(restart);
    if path.exists() {
        if let Some(why) = restart_incomplete(&path) {
            return Err(format!("[IY-F124] {restart} is incomplete: {why}; {AFTER}"));
        }
    } else if required {
        return Err(format!("[IY-F124] {restart} is missing: SU2 writes it when it finishes; {AFTER}"));
    }
    let vtk = dir.join("surface_flow.vtk");
    let mut points = None;
    if let Ok(text) = std::fs::read_to_string(&vtk) {
        match surface_vtk_points(&text) {
            Ok(n) => points = Some(n),
            Err(why) => return Err(format!("[IY-F125] surface_flow.vtk is incomplete: {why}; {AFTER}")),
        }
    } else if vtk.exists() {
        return Err("[IY-F125] surface_flow.vtk cannot be read as text".into());
    } else if required {
        return Err(format!("[IY-F125] surface_flow.vtk is missing: SU2 writes it when it finishes; {AFTER}"));
    }
    match std::fs::read_to_string(dir.join("surface_flow.csv")) {
        Ok(text) => {
            if let Some(why) = surface_csv_incomplete(&text, points) {
                return Err(format!("[IY-F125] surface_flow.csv is incomplete: {why}; {AFTER}"));
            }
        }
        Err(_) if required => return Err(format!("[IY-F125] surface_flow.csv is missing: SU2 writes it when it finishes; {AFTER}")),
        Err(_) => {}
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_tmp::TempDir;

    /// An SU2 binary restart of `n_var` variables at `n_point` points.
    fn restart_bytes(n_var: i32, n_point: i32) -> Vec<u8> {
        let mut b = Vec::new();
        for v in [RESTART_MAGIC, n_var, n_point, 0, 0] {
            b.extend_from_slice(&v.to_le_bytes());
        }
        for k in 0..n_var {
            let mut name = format!("var{k}").into_bytes();
            name.resize(33, 0);
            b.extend(name);
        }
        b.extend(std::iter::repeat_n(0x3f, 8 * (n_var * n_point) as usize));
        b
    }

    /// The legacy ASCII VTK of a surface of three points and one triangle with a scalar and a vector field, in the layout of
    /// SU2's writer (a section starts on a new line, values end with a tab, the file ends after the last value).
    fn vtk_text() -> String {
        "# vtk DataFile Version 3.0\nvtk output\nASCII\nDATASET UNSTRUCTURED_GRID\nPOINTS 3 double\n0.0e0\t0.0e0\t0.0e0\t5.0e-1\t0.0e0\t0.0e0\t1.0e0\t0.0e0\t0.0e0\t\n\
         CELLS 1\t4\n3\t0\t1\t2\t\nCELL_TYPES 1\n5\t\nPOINT_DATA 3\n\nSCALARS Density double 1\nLOOKUP_TABLE default\n1.0\t1.1\t1.2\t\n\
         VECTORS Velocity double\n1\t0\t0\t2\t0\t0\t3\t0\t0\t"
            .to_string()
    }

    #[test]
    fn a_restart_is_complete_when_it_has_the_size_its_header_gives() {
        let dir = TempDir::new("outputs_restart");
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("restart.dat");
        let whole = restart_bytes(8, 1000);
        assert_eq!(whole.len(), 20 + 33 * 8 + 8 * 8 * 1000);
        std::fs::write(&p, &whole).unwrap();
        assert_eq!(restart_incomplete(&p), None);
        // Cut anywhere: in the data, between the names and the data, in the names, in the header.
        for keep in [whole.len() - 1, whole.len() - 8, 20 + 33 * 8, 20 + 33 * 3 + 5, 19, 0] {
            std::fs::write(&p, &whole[..keep]).unwrap();
            let why = restart_incomplete(&p).unwrap_or_else(|| panic!("{keep} bytes are complete"));
            assert!(why.contains("cut") || why.contains("header"), "{keep}: {why}");
        }
        // More than the header says, and something that is not a restart.
        let mut longer = whole.clone();
        longer.push(0);
        std::fs::write(&p, &longer).unwrap();
        assert!(restart_incomplete(&p).unwrap().contains("more than"));
        std::fs::write(&p, "Density Nu_Tilde restart text that is long enough to hold a header").unwrap();
        assert!(restart_incomplete(&p).unwrap().contains("not a binary SU2 restart"));
        assert!(restart_incomplete(&dir.join("missing.dat")).unwrap().contains("cannot be read"));
    }

    #[test]
    fn the_restart_of_the_one_cut_file_of_task_1f_has_the_wrong_size_and_the_whole_one_has_the_right_one() {
        // The restart of 533 985 points and 9 variables (Basic Finner RANS, M 1.832) is 38 447 237 bytes; the cut file was
        // 36 000 676 bytes.
        let expected = 20 + 33 * 9 + 8 * 9 * 533_985u64;
        assert_eq!(expected, 38_447_237);
        assert_ne!(36_000_676, expected);
        assert_ne!((36_000_676 - 20 - 33 * 9) % (8 * 9), 0, "the cut does not even fall on a whole point");
    }

    #[test]
    fn a_surface_vtk_is_complete_when_every_count_it_announces_holds() {
        let whole = vtk_text();
        assert_eq!(surface_vtk_points(&whole), Ok(3));
        // Cut inside the last section, inside the scalar section, inside the cell data, inside the coordinates, in the header.
        for keep in [whole.len() - 4, whole.find("1.1").unwrap() + 1, whole.find("CELL_TYPES").unwrap() - 3, whole.find("5.0e-1").unwrap(), 10] {
            let why = surface_vtk_points(&whole[..keep]).expect_err(&format!("{keep} bytes are complete"));
            assert!(!why.is_empty());
        }
        // A cut inside a number can leave the count right (the value is shorter, not missing); a missing value cannot.
        assert!(surface_vtk_points(&whole.replace("3\t0\t0\t", "3\t0\t")).unwrap_err().contains("values of Velocity"));
        assert!(surface_vtk_points("POINTS 3 double").unwrap_err().contains("not a legacy VTK file"));
        // No field after POINT_DATA: nothing for the y+ check to read.
        assert!(surface_vtk_points(&whole[..whole.find("SCALARS").unwrap()]).unwrap_err().contains("no field"));
    }

    #[test]
    fn a_surface_table_is_complete_when_it_has_the_rows_of_the_surface_and_ends_with_a_newline() {
        let whole = "\"PointID\",\"x\",\"Density\"\n0, 0.0, 1.0\n1, 0.5, 1.1\n2, 1.0, 1.2\n";
        assert_eq!(surface_csv_incomplete(whole, Some(3)), None);
        assert_eq!(surface_csv_incomplete(whole, None), None);
        assert!(surface_csv_incomplete(&whole[..whole.len() - 1], Some(3)).unwrap().contains("no newline"));
        assert!(surface_csv_incomplete(&whole[..whole.len() - 6], Some(3)).unwrap().contains("last line is cut"));
        // cut exactly after a row: complete lines, too few rows
        assert!(surface_csv_incomplete("\"PointID\",\"x\",\"Density\"\n0, 0.0, 1.0\n1, 0.5, 1.1\n", Some(3)).unwrap().contains("2 rows of the 3"));
        assert!(surface_csv_incomplete("\"PointID\",\"x\",\"Density\"\n", Some(3)).unwrap().contains("0 rows of the 3"));
        assert!(surface_csv_incomplete("", Some(3)).unwrap().contains("empty"));
        assert!(surface_csv_incomplete("\"PointID\",\"x\"\n0, 0.0, 1.0\n", None).unwrap().contains("fields"));
    }

    #[test]
    fn the_files_of_a_case_directory_are_checked_together_and_a_missing_file_is_not_an_error() {
        let dir = TempDir::new("outputs_case");
        std::fs::create_dir_all(&dir).unwrap();
        assert_eq!(check_case_outputs(&dir, false), Ok(()));
        std::fs::write(dir.join("restart.dat"), restart_bytes(2, 3)).unwrap();
        std::fs::write(dir.join("surface_flow.vtk"), vtk_text()).unwrap();
        std::fs::write(dir.join("surface_flow.csv"), "\"PointID\",\"x\"\n0, 0.0\n1, 0.5\n2, 1.0\n").unwrap();
        assert_eq!(check_case_outputs(&dir, false), Ok(()));
        // each of them, cut, is an error with its own code
        let whole = restart_bytes(2, 3);
        std::fs::write(dir.join("restart.dat"), &whole[..whole.len() - 3]).unwrap();
        let e = check_case_outputs(&dir, false).unwrap_err();
        assert!(e.starts_with("[IY-F124] restart.dat is incomplete"), "{e}");
        // A table built from the run is reused by a plain `aero`: the case is solved again only when the table is built again.
        assert!(e.ends_with("solved again when the table is built again (`ignisyeet aero --force` if the run wrote a table)"), "{e}");
        std::fs::write(dir.join("restart.dat"), &whole).unwrap();
        std::fs::write(dir.join("surface_flow.vtk"), &vtk_text()[..60]).unwrap();
        assert!(check_case_outputs(&dir, false).unwrap_err().starts_with("[IY-F125] surface_flow.vtk is incomplete"));
        std::fs::write(dir.join("surface_flow.vtk"), vtk_text()).unwrap();
        std::fs::write(dir.join("surface_flow.csv"), "\"PointID\",\"x\"\n0, 0.0\n1, 0.5\n").unwrap();
        assert!(check_case_outputs(&dir, false).unwrap_err().starts_with("[IY-F125] surface_flow.csv is incomplete"));
        // the startup restart of a RANS case is checked by its name
        std::fs::write(dir.join("surface_flow.csv"), "\"PointID\",\"x\"\n0, 0.0\n1, 0.5\n2, 1.0\n").unwrap();
        std::fs::write(dir.join("restart_startup.dat"), &whole[..30]).unwrap();
        // after a stop all three files have to be there: each missing one is an error of its own
        assert_eq!(check_case_outputs(&dir, true), Ok(()));
        for (file, code) in [("surface_flow.csv", "IY-F125"), ("surface_flow.vtk", "IY-F125"), ("restart.dat", "IY-F124")] {
            let keep = std::fs::read(dir.join(file)).unwrap();
            std::fs::remove_file(dir.join(file)).unwrap();
            assert_eq!(check_case_outputs(&dir, false), Ok(()), "{file}: not required");
            let why = check_case_outputs(&dir, true).unwrap_err();
            assert!(why.starts_with(&format!("[{code}] {file} is missing")), "{file}: {why}");
            std::fs::write(dir.join(file), keep).unwrap();
        }
        assert_eq!(check_outputs(&dir, "restart.dat", false), Ok(()));
        assert!(check_outputs(&dir, "restart_startup.dat", false).unwrap_err().contains("restart_startup.dat is incomplete"));
    }
}
