// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Embeds the commit of the sources in the binary (`IGNISYEET_COMMIT`, printed by `--version`).
//!
//! The commit comes from the git checkout the sources sit in, only when that checkout's top level is the
//! workspace root: a copy extracted below another repository never reports that repository's commit. The
//! suffix `-dirty` marks sources that differ from it. A tree without a checkout (a `git archive` upload) takes the
//! commit from the environment variable `IGNISYEET_GIT_COMMIT`. When neither exists the value is `unknown`; it is
//! never a guess.

use std::path::{Path, PathBuf};
use std::process::Command;

const ENV: &str = "IGNISYEET_GIT_COMMIT";
/// Digits of the commit shown.
const SHORT: usize = 7;

/// Output of `git <args>` run in `root`; `None` when git is missing or the command fails.
fn git(root: &Path, args: &[&str]) -> Option<String> {
    let out = Command::new("git").args(args).current_dir(root).env("GIT_OPTIONAL_LOCKS", "0").output().ok()?;
    out.status.success().then(|| String::from_utf8_lossy(&out.stdout).trim().to_string())
}

fn short(hex: &str) -> String {
    hex[..SHORT].to_ascii_lowercase()
}

/// Commit of the checkout at `root` (with `-dirty` when its sources are modified), and the paths whose change
/// can alter that answer: HEAD, the refs, the sources. `None` when `root` (canonical) is not the top level of a checkout.
fn checkout(root: &Path) -> Option<(String, Vec<PathBuf>)> {
    if PathBuf::from(git(root, &["rev-parse", "--show-toplevel"])?).canonicalize().ok()? != root {
        return None;
    }
    let head = git(root, &["rev-parse", "HEAD"])?;
    if head.len() < SHORT || !head.bytes().all(|b| b.is_ascii_hexdigit()) {
        return None;
    }
    // A linked worktree keeps HEAD in its own git dir and the refs in the common one.
    let git_dir = PathBuf::from(git(root, &["rev-parse", "--absolute-git-dir"])?);
    let common = root.join(git(root, &["rev-parse", "--git-common-dir"])?);
    let mut watch =
        vec![git_dir.join("HEAD"), common.join("refs"), common.join("packed-refs"), root.join("crates"), root.join("Cargo.toml"), root.join("Cargo.lock")];
    watch.retain(|p| p.exists());
    let dirty = git(root, &["status", "--porcelain", "--", "crates", "Cargo.toml", "Cargo.lock"]).is_none_or(|s| !s.is_empty());
    Some((format!("{}{}", short(&head), if dirty { "-dirty" } else { "" }), watch))
}

fn main() {
    let root = PathBuf::from(std::env::var_os("CARGO_MANIFEST_DIR").expect("CARGO_MANIFEST_DIR")).join("../..").canonicalize().expect("workspace root");
    println!("cargo::rerun-if-env-changed={ENV}");
    let commit = if let Some((commit, watch)) = checkout(&root) {
        for p in watch {
            println!("cargo::rerun-if-changed={}", p.display());
        }
        commit
    } else {
        match std::env::var(ENV) {
            Ok(v) if v.len() >= SHORT && v.len() <= 40 && v.bytes().all(|b| b.is_ascii_hexdigit()) => short(&v),
            Ok(v) if v.is_empty() => "unknown".into(),
            Ok(v) => panic!("{ENV} must be a commit id of 7 to 40 hexadecimal digits, got '{v}'"),
            Err(_) => "unknown".into(),
        }
    };
    println!("cargo::rustc-env=IGNISYEET_COMMIT={commit}");
}
