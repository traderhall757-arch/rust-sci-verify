//! Shared verification harness for rust-sci-verify.
//!
//! A *check crate* (one per target crate, e.g. `check-puruspe`) calls
//! [`Check::run`] once per function with a closure that evaluates the target
//! crate at a reference [`Point`], then passes all results to [`finish`].
//! `finish` writes the markdown report to `reports/` and panics if the set of
//! points where the crate is wrong differs from the declared
//! [`Expected`] failures, each of which must cite a file in `findings/`.
//!
//! Reference data lives in `reference/data/*.jsonl` (format:
//! `docs/data-format.md`); the classification rules are in
//! `docs/conventions.md`.

mod check;
mod compare;
mod data;
mod isolated;
mod lockfile;
mod report;

use std::path::{Path, PathBuf};

pub use check::{Check, Expected, FunctionResult, Outcome, PointResult, expectation_problems};
pub use compare::{Verdict, classify, complex_error, rel_error, scaled_error};
pub use data::{DataError, Dataset, Header, Point, Tag, Tolerance, ToolVersion, Values};
pub use lockfile::locked_version;
pub use report::render;

/// The workspace root (two levels above this crate's manifest).
#[must_use]
pub fn workspace_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// Writes the report for `crate_name` and panics unless every crate-wrong
/// point is exactly matched by an [`Expected`] entry that cites an existing
/// findings file.
///
/// # Panics
///
/// On any unexpected failure, unexpected pass, missing findings file, or if
/// the report or `Cargo.lock` cannot be read or written.
pub fn finish(crate_name: &str, results: &[FunctionResult]) {
    // Package names use hyphens: find_peaks is checked by check-find-peaks.
    let test = format!("cargo test -p check-{}", crate_name.replace('_', "-"));
    write_and_judge("Cargo.lock", &test, crate_name, results);
}

/// [`finish`] for a check crate outside the workspace, in the directory `dir`
/// of the repository, which has a `Cargo.lock` of its own.
///
/// # Panics
///
/// As [`finish`].
pub fn finish_outside(dir: &str, crate_name: &str, results: &[FunctionResult]) {
    let test = format!("cargo test --manifest-path {dir}/Cargo.toml");
    write_and_judge(&format!("{dir}/Cargo.lock"), &test, crate_name, results);
}

/// `lock`: the lock file that has the crate's version, relative to the
/// repository; `test`: the command that runs the check, for the report.
fn write_and_judge(lock: &str, test: &str, crate_name: &str, results: &[FunctionResult]) {
    let root = workspace_root();
    let lock = std::fs::read_to_string(root.join(lock)).expect("read Cargo.lock");
    let version = locked_version(&lock, crate_name).expect("crate version in Cargo.lock");
    let path = root
        .join("reports")
        .join(format!("{crate_name}-{version}.md"));
    std::fs::create_dir_all(root.join("reports")).expect("create reports/");
    std::fs::write(&path, render(crate_name, &version, test, results)).expect("write report");
    let problems = expectation_problems(results, &root.join("findings"));
    assert!(
        problems.is_empty(),
        "{} problem(s) (full report: {}):\n{}",
        problems.len(),
        path.display(),
        problems.join("\n")
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::data::tests::sample;

    /// `finish` writes the report and returns when nothing is wrong. It must
    /// write the report and then panic, listing every problem, when a crate
    /// is wrong where no failure is expected. The report goes to
    /// the real `reports/` directory (the root is fixed), so the test uses
    /// the `harness` package, which has no committed report, and removes the
    /// file again before checking the outcome.
    #[test]
    fn finish_writes_the_report_and_panics_only_on_problems() {
        let check = Check {
            function: "t::f",
            dataset: "f",
            expected: &[],
        };
        let result = check.run_on(Dataset::parse(&sample()).unwrap(), |_| Outcome::scalar(0.2));
        let root = workspace_root();
        let lock = std::fs::read_to_string(root.join("Cargo.lock")).unwrap();
        let version = locked_version(&lock, "harness").unwrap();
        let report = root.join("reports").join(format!("harness-{version}.md"));
        // A committed report at this path would be overwritten and deleted.
        assert!(!report.exists());

        // No results, so nothing is wrong: the report is written and
        // `finish` returns normally.
        let clean = std::panic::catch_unwind(|| finish("harness", &[]));
        let written = std::fs::read_to_string(&report);
        std::fs::remove_file(&report).unwrap();
        assert!(clean.is_ok());
        let written = written.unwrap();
        assert!(written.starts_with("# harness "));
        assert!(written.contains("`cargo test -p check-harness`"));

        let outcome = std::panic::catch_unwind(|| finish("harness", &[result]));
        let written = std::fs::read_to_string(&report);
        std::fs::remove_file(&report).unwrap();

        assert!(written.unwrap().contains("t::f"));
        let payload = outcome.expect_err("finish must panic");
        let message = payload.downcast_ref::<String>().unwrap();
        assert!(
            message.starts_with("2 problem(s) (full report: "),
            "{message}"
        );
        assert!(
            message.contains(&format!("harness-{version}.md):\n")),
            "{message}"
        );
        assert_eq!(
            message.matches("unexpected CrateWrong").count(),
            2,
            "{message}"
        );
    }

    /// `finish_outside` takes the version from the lock file in the given
    /// directory (the workspace's has no dierckx-sys), names the command that
    /// works there, and panics on a problem as `finish` does.
    #[test]
    fn finish_outside_uses_the_other_lock_file() {
        let dir = "crates/check-splinify";
        let root = workspace_root();
        let lock = std::fs::read_to_string(root.join(dir).join("Cargo.lock")).unwrap();
        let version = locked_version(&lock, "dierckx-sys").unwrap();
        let report = root
            .join("reports")
            .join(format!("dierckx-sys-{version}.md"));
        assert!(!report.exists());

        let check = Check {
            function: "t::f",
            dataset: "f",
            expected: &[],
        };
        let result = check.run_on(Dataset::parse(&sample()).unwrap(), |_| Outcome::scalar(0.2));
        let outcome = std::panic::catch_unwind(|| finish_outside(dir, "dierckx-sys", &[result]));
        let written = std::fs::read_to_string(&report);
        std::fs::remove_file(&report).unwrap();

        assert!(
            written
                .unwrap()
                .contains("`cargo test --manifest-path crates/check-splinify/Cargo.toml`")
        );
        let payload = outcome.expect_err("finish_outside must panic");
        let message = payload.downcast_ref::<String>().unwrap();
        assert!(message.starts_with("2 problem(s)"), "{message}");
    }
}
