"""Tests for the choice of test packages per mutant."""

from pathlib import Path

import mutant_test_packages as mtp

ROOT = Path("/repo")


def package(name: str, *deps: str) -> dict:
    return {
        "name": name,
        "manifest_path": f"/repo/crates/{name}/Cargo.toml",
        "dependencies": [{"name": d} for d in deps],
    }


PACKAGES = [
    package("harness", "serde"),
    package("puruspe-fix"),
    package("statrs-fix", "statrs"),
    package("check-puruspe", "harness", "puruspe", "puruspe-fix"),
    package("check-statrs", "harness", "statrs"),
    package("check-statrs-fix", "harness", "statrs", "statrs-fix"),
]


def test_changed_files_reads_new_paths_of_rust_files():
    diff = (
        "--- a/crates/statrs-fix/src/lib.rs\n+++ b/crates/statrs-fix/src/lib.rs\n"
        "--- /dev/null\n+++ b/crates/check-statrs-fix/src/verify.rs\n"
        "+++ b/docs/status.md\n"
    )
    assert mtp.changed_files(diff) == [
        "crates/statrs-fix/src/lib.rs",
        "crates/check-statrs-fix/src/verify.rs",
    ]


def test_a_fix_crate_is_tested_by_itself_and_its_check_crate():
    files = ["crates/statrs-fix/src/function/erf.rs"]
    assert mtp.select(PACKAGES, ROOT, files) == ["check-statrs-fix", "statrs-fix"]


def test_harness_changes_test_every_dependent_but_check_statrs():
    assert mtp.select(PACKAGES, ROOT, ["crates/harness/src/check.rs"]) == [
        "check-puruspe",
        "check-statrs-fix",
        "harness",
    ]


def test_no_package_in_the_diff_tests_everything_but_check_statrs():
    assert mtp.select(PACKAGES, ROOT, ["build.rs"]) == [
        "check-puruspe",
        "check-statrs-fix",
        "harness",
        "puruspe-fix",
        "statrs-fix",
    ]


def test_a_prefix_of_a_crate_name_is_not_that_crate():
    files = ["crates/statrs-fix/src/lib.rs"]
    assert "check-statrs" not in mtp.select(PACKAGES, ROOT, files)
    assert "check-statrs" not in mtp.select(PACKAGES, ROOT, ["crates/check-statrs/src/a.rs"])
    assert len(mtp.select(PACKAGES, ROOT, ["crates/check-statrs/src/a.rs"])) == 5
