// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! `--version` names the commit of the sources the binary was built from: the commit of the checkout (with
//! `-dirty` for modified sources), or `unknown` when the tree has no checkout and `IGNISYEET_GIT_COMMIT` is not set.

use std::path::Path;
use std::process::Command;

/// The commit token of the first line of `--version`.
fn reported_commit() -> String {
    let out = Command::new(env!("CARGO_BIN_EXE_ignisyeet")).arg("--version").output().unwrap();
    assert!(out.status.success());
    let text = String::from_utf8(out.stdout).unwrap();
    let line = text.lines().next().unwrap();
    let rest = line
        .strip_prefix(&format!("IgnisYeet {} (commit ", env!("CARGO_PKG_VERSION")))
        .unwrap_or_else(|| panic!("the first line of --version does not start with the version and the commit: {line}"));
    rest.split_once(')').unwrap_or_else(|| panic!("no closing parenthesis after the commit: {line}")).0.to_string()
}

#[test]
fn version_carries_a_commit() {
    let c = reported_commit();
    let id = c.strip_suffix("-dirty").unwrap_or(&c);
    assert!(id == "unknown" || (id.len() == 7 && id.bytes().all(|b| b.is_ascii_hexdigit())), "unexpected commit token '{c}'");
}

/// In the checkout this test runs from, the reported commit is the commit of HEAD at the time of the build (a
/// binary built before the last commit fails here).
#[test]
fn version_commit_is_head_of_the_checkout() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..").canonicalize().unwrap();
    let git = |args: &[&str]| {
        Command::new("git")
            .args(args)
            .current_dir(&root)
            .output()
            .ok()
            .filter(|o| o.status.success())
            .map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string())
    };
    let Some(top) = git(&["rev-parse", "--show-toplevel"]).and_then(|t| Path::new(&t).canonicalize().ok()) else { return };
    let Some(head) = git(&["rev-parse", "HEAD"]) else { return };
    if top != root {
        return;
    }
    let c = reported_commit();
    assert_eq!(c.strip_suffix("-dirty").unwrap_or(&c), &head[..7], "--version reports a commit other than HEAD");
}
