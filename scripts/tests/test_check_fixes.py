"""Tests for scripts/check_fixes.py, on a small fake upstream crate and patch."""

from pathlib import Path

import check_fixes
import pytest

UPSTREAM = """\
const K: f64 = 2.0;
const T: [f64; 2] = [
    1.0,
    2.0,
];

/// Doc.
pub fn f(x: f64) -> f64 {
    x * K
}

fn g(x: f64) -> f64 {
    x + 1.0
}
"""

PATCH = """\
--- a/src/lib.rs
+++ b/src/lib.rs
@@ -8,4 +8,4 @@
 pub fn f(x: f64) -> f64 {
-    x * K
+    x * K + 1.0
 }

"""

FIXED_F = "pub fn f(x: f64) -> f64 {\n    x * K + 1.0\n}"


def write(root: Path, rel: str, text: str) -> None:
    p = root / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text)


def setup(root: Path, copy: str, patch: str = PATCH) -> dict[str, Path]:
    """A workspace with one fix crate, and the fake upstream crate it patches."""
    write(root, "upstream/Cargo.toml", '[package]\nname = "up"\n')
    write(root, "upstream/src/lib.rs", UPSTREAM)
    write(root, "ws/Cargo.toml", '[workspace]\nmembers = ["crates/up-fix", "crates/other"]\n')
    write(root, "ws/crates/other/Cargo.toml", '[package]\nname = "other"\n')
    write(
        root,
        "ws/crates/up-fix/Cargo.toml",
        '[package]\nname = "up-fix"\n\n[package.metadata.rsv.fix]\nupstream = "up"\n'
        'patch = "fixes/up/0001.patch"\nitems = { "src/lib.rs" = ["f", "K", "T"] }\n',
    )
    write(root, "ws/crates/up-fix/src/lib.rs", copy)
    write(root, "ws/fixes/up/0001.patch", patch)
    return {"up": root / "upstream"}


GOOD_COPY = (
    "use x;\n\nconst K: f64 = 2.0;\n#[rustfmt::skip]\nconst T: [f64; 2] = [\n    1.0,\n"
    "    2.0,\n];\n\n/// Our doc.\n#[rustfmt::skip]\n" + FIXED_F + "\n"
)


def test_extract_item_fn_and_consts():
    assert check_fixes.extract_item(UPSTREAM, "K") == "const K: f64 = 2.0;"
    assert (
        check_fixes.extract_item(UPSTREAM, "T") == "const T: [f64; 2] = [\n    1.0,\n    2.0,\n];"
    )
    assert check_fixes.extract_item(UPSTREAM, "f") == "pub fn f(x: f64) -> f64 {\n    x * K\n}"
    assert check_fixes.extract_item(UPSTREAM, "g") == "fn g(x: f64) -> f64 {\n    x + 1.0\n}"
    assert check_fixes.extract_item("pub(crate) fn h() {\n}\n", "h") == "pub(crate) fn h() {\n}"


def test_extract_item_absent_or_unterminated():
    assert check_fixes.extract_item(UPSTREAM, "missing") is None
    # A name that only prefixes another item does not match it.
    assert check_fixes.extract_item(UPSTREAM, "fn") is None
    assert check_fixes.extract_item("fn f() {\n    1\n", "f") is None


IMPLS = """\
pub struct S {
    a: f64,
}

impl S {
    pub fn new(a: f64) -> S {
        S { a }
    }
}

impl Tr for S {
    /// Doc.
    fn get(&self) -> f64 {
        self.a
    }

    fn twice(&self) -> f64 {
        2.0 * self.a
    }
}

impl Other for S {
    fn missing_end(&self) -> f64 {
        self.a
}
"""


def test_extract_item_struct():
    assert check_fixes.extract_item(IMPLS, "S") == "pub struct S {\n    a: f64,\n}"


def test_extract_item_enum():
    source = "enum E {\n    A,\n    B,\n}\n\npub enum Other {\n    A,\n}\n"
    assert check_fixes.extract_item(source, "E") == "enum E {\n    A,\n    B,\n}"
    assert check_fixes.extract_item(source, "Other") == "pub enum Other {\n    A,\n}"
    assert check_fixes.extract_item(source, "A") is None


def test_extract_item_method_of_a_generic_impl_with_a_where_clause():
    source = (
        "impl<T> S<T> {\n    fn a() {\n    }\n}\n\nimpl<T> Tr for S<T>\nwhere\n    T: Copy,\n{\n"
        "    fn a() -> T {\n        t()\n    }\n}\n"
    )
    assert check_fixes.extract_item(source, "impl<T> S<T> fn a") == "    fn a() {\n    }"
    assert check_fixes.extract_item(source, "impl<T> Tr for S<T> fn a") == (
        "    fn a() -> T {\n        t()\n    }"
    )
    # The start of a header is not the header.
    assert check_fixes.extract_item(source, "impl<T> Tr fn a") is None
    assert check_fixes.extract_item(source, "impl<T> Tr for S<T> fn b") is None


def test_extract_item_methods():
    assert check_fixes.extract_item(IMPLS, "impl S fn new") == (
        "    pub fn new(a: f64) -> S {\n        S { a }\n    }"
    )
    assert check_fixes.extract_item(IMPLS, "impl Tr for S fn get") == (
        "    fn get(&self) -> f64 {\n        self.a\n    }"
    )
    assert check_fixes.extract_item(IMPLS, "impl Tr for S fn twice") == (
        "    fn twice(&self) -> f64 {\n        2.0 * self.a\n    }"
    )


def test_extract_item_method_absent():
    # A method of another impl block, an absent block or method, and a
    # method whose block ends before it does.
    assert check_fixes.extract_item(IMPLS, "impl S fn get") is None
    assert check_fixes.extract_item(IMPLS, "impl Nope for S fn get") is None
    assert check_fixes.extract_item(IMPLS, "impl Tr for S fn nope") is None
    assert check_fixes.extract_item(IMPLS, "impl Other for S fn missing_end") is None
    assert check_fixes.extract_item("impl S {\n    fn f() {\n", "impl S fn f") is None


def test_extract_item_method_in_a_later_block_with_the_same_header():
    source = "impl S {\n    fn f() {\n    }\n}\n\nimpl S {\n    fn g() {\n    }\n}\n"
    assert check_fixes.extract_item(source, "impl S fn g") == "    fn g() {\n    }"


TRAITS = """\
pub trait Tr<K: Ord>:
    Sized
{
    fn get(&self) -> K;

    /// Doc.
    fn twice(&self) -> u32 {
        2
    }
}

trait Short {
    fn open(&self) -> u32 {
        1
}
"""


def test_extract_item_trait_methods():
    # A provided method of a trait whose header spans two lines, and a
    # required one (its signature line).
    assert check_fixes.extract_item(TRAITS, "trait Tr fn twice") == (
        "    fn twice(&self) -> u32 {\n        2\n    }"
    )
    assert check_fixes.extract_item(TRAITS, "trait Tr fn get") == "    fn get(&self) -> K;"


def test_extract_item_trait_method_absent():
    # An absent method or trait, a method whose trait ends before it does,
    # and an impl method named as a trait one.
    assert check_fixes.extract_item(TRAITS, "trait Tr fn nope") is None
    assert check_fixes.extract_item(TRAITS, "trait Nope fn twice") is None
    assert check_fixes.extract_item(TRAITS, "trait Short fn open") is None
    assert check_fixes.extract_item(IMPLS, "trait S fn new") is None
    assert check_fixes.extract_item("pub trait T {\n    fn f() {\n", "trait T fn f") is None


def test_matching_copy_passes(tmp_path):
    ups = setup(tmp_path, GOOD_COPY)
    assert check_fixes.fix_crates(tmp_path / "ws")[0][0] == "up-fix"
    assert check_fixes.problems(tmp_path / "ws", ups, run_tests=False) == []


def test_copy_that_differs_from_the_patch_fails(tmp_path):
    ups = setup(tmp_path, GOOD_COPY.replace("x * K + 1.0", "x * K + 2.0"))
    assert check_fixes.problems(tmp_path / "ws", ups, run_tests=False) == [
        "up-fix: f differs from patched src/lib.rs"
    ]


def test_copy_of_the_unpatched_code_fails(tmp_path):
    ups = setup(tmp_path, GOOD_COPY.replace("x * K + 1.0", "x * K"))
    assert check_fixes.problems(tmp_path / "ws", ups, run_tests=False) == [
        "up-fix: f differs from patched src/lib.rs"
    ]


def test_missing_items_are_reported(tmp_path):
    ups = setup(tmp_path, GOOD_COPY.replace("const K: f64 = 2.0;\n", ""))
    fix_toml = tmp_path / "ws/crates/up-fix/Cargo.toml"
    fix_toml.write_text(fix_toml.read_text().replace('"T"]', '"T", "nope"]'))
    assert check_fixes.problems(tmp_path / "ws", ups, run_tests=False) == [
        "up-fix: K not found in the fix crate",
        "up-fix: nope not found in patched src/lib.rs",
    ]


def test_items_of_the_same_name_are_compared_in_the_file_of_the_same_path(tmp_path):
    # Two upstream files have a function f; the fix crate has both files, and
    # a file of its own whose path upstream does not have.
    ups = setup(tmp_path, "mod a;\nmod b;\n" + GOOD_COPY)
    other = "pub fn f() {\n    other();\n}\n"
    third = "fn h() {\n    third();\n}\n"
    write(tmp_path, "upstream/src/a.rs", other)
    write(tmp_path, "upstream/src/deep/b.rs", third)
    write(tmp_path, "ws/crates/up-fix/src/a.rs", other)
    write(tmp_path, "ws/crates/up-fix/src/b.rs", third)
    fix_toml = tmp_path / "ws/crates/up-fix/Cargo.toml"
    items = '"T"], "src/a.rs" = ["f"], "src/deep/b.rs" = ["h"]'
    fix_toml.write_text(fix_toml.read_text().replace('"T"]', items))
    assert check_fixes.problems(tmp_path / "ws", ups, run_tests=False) == []

    # Each file's own f counts, not the first one found.
    write(tmp_path, "ws/crates/up-fix/src/a.rs", other.replace("other()", "wrong()"))
    assert check_fixes.problems(tmp_path / "ws", ups, run_tests=False) == [
        "up-fix: f differs from patched src/a.rs"
    ]
    write(tmp_path, "ws/crates/up-fix/src/a.rs", "")
    assert check_fixes.problems(tmp_path / "ws", ups, run_tests=False) == [
        "up-fix: f not found in the fix crate"
    ]


def test_patch_that_does_not_apply_fails(tmp_path):
    ups = setup(tmp_path, GOOD_COPY, patch=PATCH.replace("x * K\n", "x * Q\n"))
    found = check_fixes.problems(tmp_path / "ws", ups, run_tests=False)
    assert len(found) == 1
    assert found[0].startswith("up-fix: fixes/up/0001.patch does not apply")


def test_unknown_upstream_fails(tmp_path):
    setup(tmp_path, GOOD_COPY)
    assert check_fixes.problems(tmp_path / "ws", {}, run_tests=False) == [
        "up-fix: upstream crate 'up' is not a locked dependency"
    ]


def test_patched_upstream_tests_run(tmp_path):
    # A real (tiny) crate: its test fails after the patch, so --run-tests reports it.
    ups = setup(tmp_path, GOOD_COPY)
    write(
        tmp_path,
        "upstream/Cargo.toml",
        '[package]\nname = "up"\nversion = "0.1.0"\nedition = "2021"\n',
    )
    write(
        tmp_path,
        "upstream/src/lib.rs",
        UPSTREAM + "\n#[test]\nfn t() {\n    assert_eq!(f(1.0), 2.0);\n}\n",
    )
    write(
        tmp_path,
        "upstream/Cargo.lock",
        'version = 4\n\n[[package]]\nname = "up"\nversion = "0.1.0"\n',
    )
    found = check_fixes.problems(tmp_path / "ws", ups, run_tests=True)
    assert len(found) == 1
    assert found[0].startswith("up-fix: patched upstream tests fail:")


def test_patched_tests_use_the_given_lock_file_and_features(tmp_path):
    # The upstream release has no Cargo.lock, and its only test fails, but
    # only exists with a feature.
    ups = setup(tmp_path, GOOD_COPY)
    write(
        tmp_path,
        "upstream/Cargo.toml",
        '[package]\nname = "up"\nversion = "0.1.0"\nedition = "2021"\n\n[features]\nextra = []\n',
    )
    write(
        tmp_path,
        "upstream/src/lib.rs",
        UPSTREAM
        # CI builds with -D warnings: nothing may be unused.
        + "\npub fn h() -> f64 {\n    g(T[0])\n}\n"
        + '\n#[cfg(feature = "extra")]\n#[test]\nfn t() {\n    assert_eq!(f(1.0), 2.0);\n}\n',
    )
    found = check_fixes.problems(tmp_path / "ws", ups, run_tests=True)
    assert len(found) == 1
    assert "--locked" in found[0]  # cargo refuses to write a lock file

    fix_toml = tmp_path / "ws/crates/up-fix/Cargo.toml"
    write(
        tmp_path,
        "ws/fixes/up/Cargo.lock",
        'version = 4\n\n[[package]]\nname = "up"\nversion = "0.1.0"\n',
    )
    with_lock = fix_toml.read_text() + '\nlock = "fixes/up/Cargo.lock"\n'
    fix_toml.write_text(with_lock)
    assert check_fixes.problems(tmp_path / "ws", ups, run_tests=True) == []

    fix_toml.write_text(with_lock + 'test_features = ["extra"]\n')
    found = check_fixes.problems(tmp_path / "ws", ups, run_tests=True)
    assert len(found) == 1
    assert "test result: FAILED. 0 passed; 1 failed" in found[0]


def test_patched_tests_draw_the_same_numbers_in_every_run(tmp_path):
    # The standard library takes the keys of a `RandomState` from the operating system
    # once per thread, by the same call as the crate `rand` its seeds.
    ups = setup(tmp_path, GOOD_COPY)
    package = 'name = "up"\nversion = "0.1.0"\n'
    write(tmp_path, "upstream/Cargo.toml", f'[package]\n{package}edition = "2021"\n')
    write(tmp_path, "upstream/Cargo.lock", f"version = 4\n\n[[package]]\n{package}")
    write(
        tmp_path,
        "upstream/src/lib.rs",
        UPSTREAM
        + "\npub fn h() -> f64 {\n    g(T[0])\n}\n"
        + "\n#[test]\nfn t() {\n    use std::hash::{BuildHasher, RandomState};\n"
        + "    let draw = || std::thread::spawn(|| RandomState::new().hash_one(1)).join();\n"
        + "    assert_eq!(draw().unwrap(), draw().unwrap());\n}\n",
    )
    assert check_fixes.problems(tmp_path / "ws", ups, run_tests=True) == []


def test_patched_tests_run_despite_warnings_only_if_the_fix_crate_gives_a_reason(
    tmp_path, monkeypatch
):
    ups = setup(tmp_path, GOOD_COPY)
    package = 'name = "up"\nversion = "0.1.0"\n'
    write(tmp_path, "upstream/Cargo.toml", f'[package]\n{package}edition = "2021"\n')
    write(tmp_path, "upstream/Cargo.lock", f"version = 4\n\n[[package]]\n{package}")
    # The warning is for the unused `g`, and the test fails.
    test = "\n#[test]\nfn t() {\n    assert_eq!(f(T[0]), 4.0);\n}\n"
    write(tmp_path, "upstream/src/lib.rs", UPSTREAM + test)
    monkeypatch.setenv("RUSTFLAGS", "-D warnings")
    found = check_fixes.problems(tmp_path / "ws", ups, run_tests=True)
    assert len(found) == 1
    assert "function `g` is never used" in found[0]

    fix_toml = tmp_path / "ws/crates/up-fix/Cargo.toml"
    fix_toml.write_text(fix_toml.read_text() + '\nupstream_warnings = "g is unused"\n')
    found = check_fixes.problems(tmp_path / "ws", ups, run_tests=True)
    assert len(found) == 1
    assert "test result: FAILED. 0 passed; 1 failed" in found[0]

    write(tmp_path, "upstream/src/lib.rs", UPSTREAM + test.replace("4.0", "3.0"))
    assert check_fixes.problems(tmp_path / "ws", ups, run_tests=True) == []


def test_rustflags():
    assert check_fixes.rustflags({}, "") == {}
    assert check_fixes.rustflags({}, "-D warnings") == {"RUSTFLAGS": "-D warnings"}
    blank = {"upstream_warnings": " "}  # no reason
    assert check_fixes.rustflags(blank, "-D warnings") == {"RUSTFLAGS": "-D warnings"}
    reason = {"upstream_warnings": "g is unused"}
    assert check_fixes.rustflags(reason, "-D warnings") == {
        "RUSTFLAGS": "-D warnings --cap-lints=warn"
    }
    assert check_fixes.rustflags(reason, "") == {"RUSTFLAGS": "--cap-lints=warn"}


def test_patched_tests_run_with_the_rust_version_of_the_repository(tmp_path):
    assert check_fixes.toolchain(tmp_path) == {}
    write(tmp_path, "rust-toolchain.toml", '[toolchain]\nchannel = "1.97.0"\n')
    assert check_fixes.toolchain(tmp_path) == {"RUSTUP_TOOLCHAIN": "1.97.0"}


def test_seeds_are_for_linux_only(tmp_path, monkeypatch):
    monkeypatch.setattr(check_fixes.sys, "platform", "darwin")
    assert check_fixes.fixed_seeds(tmp_path) == {}


def test_drop_dev_dependencies():
    manifest = (
        '[package]\nname = "up"\n\n[dependencies.a]\nversion = "1"\n[dev-dependencies.plot]\n'
        'version = "0.3"\nfeatures = [\n    "x",\n]\n\n[dev-dependencies.plotter]\nversion = "2"\n'
    )
    assert check_fixes.drop_dev_dependencies(manifest, []) == manifest
    assert check_fixes.drop_dev_dependencies(manifest, ["plot"]) == (
        '[package]\nname = "up"\n\n[dependencies.a]\nversion = "1"\n[dev-dependencies.plotter]\n'
        'version = "2"\n'
    )
    both = check_fixes.drop_dev_dependencies(manifest, ["plot", "plotter"])
    assert both == '[package]\nname = "up"\n\n[dependencies.a]\nversion = "1"\n'
    # A dependency that is not one of the tests' is an error, not a silent no.
    with pytest.raises(ValueError, match="dev-dependencies.a"):
        check_fixes.drop_dev_dependencies(manifest, ["a"])


def test_test_command():
    every = ["cargo", "test", "-q", "--locked"]
    assert check_fixes.test_command({}) == every
    fix = {"test_targets": ["--lib"], "test_features": ["a", "b"]}
    assert check_fixes.test_command(fix) == [*every, "--lib", "--features", "a,b"]


PATCH_2 = """\
--- a/src/lib.rs
+++ b/src/lib.rs
@@ -12,3 +12,3 @@
 fn g(x: f64) -> f64 {
-    x + 1.0
+    x + 3.0
 }
"""


def two_patches(root: Path, second: str) -> None:
    """Makes the fix crate a series of two patches, the second one `second`."""
    write(root, "ws/fixes/up/0002.patch", second)
    fix_toml = root / "ws/crates/up-fix/Cargo.toml"
    fix_toml.write_text(
        fix_toml.read_text()
        .replace(
            'patch = "fixes/up/0001.patch"',
            'patch = ["fixes/up/0001.patch", "fixes/up/0002.patch"]',
        )
        .replace('"T"]', '"T", "g"]')
    )


def test_series_of_patches_applies_in_order(tmp_path):
    ups = setup(tmp_path, GOOD_COPY + "\nfn g(x: f64) -> f64 {\n    x + 3.0\n}\n")
    two_patches(tmp_path, PATCH_2)
    assert check_fixes.problems(tmp_path / "ws", ups, run_tests=False) == []


def test_series_checks_the_items_of_every_patch(tmp_path):
    # The copy of g is the unpatched one: the second patch is not in the fix crate.
    ups = setup(tmp_path, GOOD_COPY + "\nfn g(x: f64) -> f64 {\n    x + 1.0\n}\n")
    two_patches(tmp_path, PATCH_2)
    assert check_fixes.problems(tmp_path / "ws", ups, run_tests=False) == [
        "up-fix: g differs from patched src/lib.rs"
    ]


def test_series_reports_the_patch_that_does_not_apply(tmp_path):
    ups = setup(tmp_path, GOOD_COPY + "\nfn g(x: f64) -> f64 {\n    x + 3.0\n}\n")
    two_patches(tmp_path, PATCH_2.replace("x + 1.0", "x + 9.0"))
    found = check_fixes.problems(tmp_path / "ws", ups, run_tests=False)
    assert len(found) == 1
    assert found[0].startswith("up-fix: fixes/up/0002.patch does not apply")
