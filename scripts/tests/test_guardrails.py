"""Tests for the guardrail scripts, on small fake workspaces."""

import subprocess
from pathlib import Path

import check_api_tests
import check_orphans
import check_pins
import outside
import pytest


def write(root: Path, rel: str, text: str) -> None:
    p = root / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text)


def crate(root: Path, name: str, role: str | None, src: str, deps: str = "") -> None:
    meta = f'\n[package.metadata.rsv]\nrole = "{role}"\n' if role else ""
    write(root, f"crates/{name}/Cargo.toml", f'[package]\nname = "{name}"\n{meta}{deps}')
    write(root, f"crates/{name}/src/lib.rs", src)


def workspace(root: Path, *members: str) -> None:
    listed = ", ".join(f'"crates/{m}"' for m in members)
    write(root, "Cargo.toml", f"[workspace]\nmembers = [{listed}]\n")


# check_orphans


def test_dep_info_path_for_libraries_and_test_binaries():
    deps = Path("/t/debug/deps")
    assert check_orphans.dep_info_path(deps / "libharness-ab12.rlib") == deps / "harness-ab12.d"
    assert check_orphans.dep_info_path(deps / "libharness-ab12.rmeta") == deps / "harness-ab12.d"
    assert check_orphans.dep_info_path(deps / "harness-ab12") == deps / "harness-ab12.d"
    assert check_orphans.dep_info_path(deps / "libfoo-1.so") == deps / "foo-1.d"


def test_parse_dep_info_and_orphans(tmp_path):
    write(tmp_path, "crates/a/src/lib.rs", "")
    write(tmp_path, "crates/a/src/used.rs", "")
    write(tmp_path, "crates/a/src/stray.rs", "")
    write(tmp_path, "crates/a/target/x.rs", "")
    text = (
        f"{tmp_path}/out.d: crates/a/src/lib.rs crates/a/src/used.rs\n\n"
        "crates/a/src/lib.rs:\n"
        f"{tmp_path}/crates/a/src/used.rs:\n"
        "Cargo.toml:\n"
    )
    compiled = check_orphans.parse_dep_info(text, tmp_path)
    assert compiled == {
        (tmp_path / "crates/a/src/lib.rs").resolve(),
        (tmp_path / "crates/a/src/used.rs").resolve(),
    }
    stray = (tmp_path / "crates/a/src/stray.rs").resolve()
    assert check_orphans.orphans(tmp_path / "crates", compiled, []) == [stray]
    # A crate outside the workspace is left out, and only that crate.
    write(tmp_path, "crates/ab/src/lib.rs", "")
    other = (tmp_path / "crates/ab/src/lib.rs").resolve()
    left_out = [tmp_path / "crates/a"]
    assert check_orphans.orphans(tmp_path / "crates", compiled, left_out) == [other]


# check_api_tests


def test_api_rules(tmp_path):
    workspace(tmp_path, "impl", "check-impl", "tool", "norole")
    crate(
        tmp_path,
        "impl",
        "implementation",
        "pub fn fresnel() {}\npub(crate) fn hidden() {}\npub fn sici() {}\n",
    )
    crate(tmp_path, "check-impl", "check", 'const C: &str = "x"; // function: "impl::fresnel"\n')
    crate(tmp_path, "tool", "harness", "pub fn anything() {}\n")
    crate(tmp_path, "norole", None, "")
    found = check_api_tests.problems(tmp_path)
    # fresnel is checked; pub(crate) hidden is internal; sici is not checked.
    assert found == [
        "impl: pub fn sici has no reference check",
        "norole: [package.metadata.rsv] role must be one of ['check', 'harness', 'implementation']",
    ]


def test_check_crates_must_not_export(tmp_path):
    workspace(tmp_path, "check-x")
    crate(tmp_path, "check-x", "check", "pub fn helper() {}\n")
    assert check_api_tests.problems(tmp_path) == [
        "check-x: check crates must not define pub fn (helper)"
    ]


# check_pins


def pinned_repo(
    root: Path, toolchain="1.97.0", py_dep="scipy==1.18.1", target='"=0.4.4"', tool="x@1.0"
):
    write(root, "rust-toolchain.toml", f'[toolchain]\nchannel = "{toolchain}"\n')
    write(root, "Cargo.lock", "")
    write(root, "reference/uv.lock", "")
    write(
        root,
        "reference/pyproject.toml",
        f'[project]\ndependencies = ["{py_dep}"]\n[dependency-groups]\ndev = ["pytest==9.1.1"]\n',
    )
    workspace(root, "check-p")
    crate(
        root,
        "check-p",
        "check",
        "",
        f"[dev-dependencies]\nh = {{ workspace = true }}\np = {target}\n",
    )
    write(root, ".github/workflows/ci.yml", f"steps:\n  - with:\n      tool: {tool}\n")
    subprocess.run(["git", "init", "-q"], cwd=root, check=True)
    subprocess.run(["git", "add", "-A"], cwd=root, check=True)


def test_pins_clean(tmp_path):
    pinned_repo(tmp_path)
    assert check_pins.problems(tmp_path) == []


def test_pins_violations(tmp_path):
    pinned_repo(tmp_path, toolchain="stable", py_dep="scipy>=1", target='"0.4"', tool="x@1,y")
    subprocess.run(["git", "rm", "-q", "--cached", "Cargo.lock"], cwd=tmp_path, check=True)
    assert check_pins.problems(tmp_path) == [
        "rust-toolchain.toml: channel 'stable' is not an exact x.y.z release",
        "Cargo.lock: not committed",
        "reference/pyproject.toml: 'scipy>=1' is not pinned with ==",
        "crates/check-p: p = '0.4' is not pinned with =x.y.z",
        "ci.yml: install-action tool 'y' has no @version",
    ]


# outside.py: crates outside the workspace

TABLES = """[workspace.package]
edition = "2024"
[workspace.lints.rust]
unused = "deny"
"""


def repo_with_a_crate_outside(root: Path) -> None:
    """A clean repository whose crate check-q is excluded from the workspace."""
    pinned_repo(root)
    members = (root / "Cargo.toml").read_text()
    write(root, "Cargo.toml", f'{members}exclude = ["crates/check-q"]\n{TABLES}')
    crate(root, "check-q", "check", "", f'[dev-dependencies]\nq = "=1.0.0"\n{TABLES}')
    write(root, "crates/check-q/Cargo.lock", "")
    for file, steps in (("ci.yml", outside.CI_STEPS), ("weekly.yml", outside.WEEKLY_STEPS)):
        lines = "".join(f"      - run: {s.format(dir='crates/check-q')}\n" for s in steps)
        other = "  other:\n    steps:\n      - run: true\n"
        write(root, f".github/workflows/{file}", f"jobs:\n  q:\n    steps:\n{lines}\n{other}")
    subprocess.run(["git", "add", "-A"], cwd=root, check=True)


def test_a_crate_outside_the_workspace_is_covered(tmp_path):
    repo_with_a_crate_outside(tmp_path)
    assert outside.members(tmp_path) == ["crates/check-p"]
    assert outside.outside(tmp_path) == ["crates/check-q"]
    assert outside.report_prefix("crates/check-q") == "q-"
    assert check_pins.problems(tmp_path) == []
    assert check_api_tests.problems(tmp_path) == []
    write(tmp_path, "crates/check-q/src/lib.rs", "pub fn helper() {}\n")
    assert check_api_tests.problems(tmp_path) == [
        "check-q: check crates must not define pub fn (helper)"
    ]


def test_a_crate_outside_must_be_pinned_and_keep_our_lints(tmp_path):
    repo_with_a_crate_outside(tmp_path)
    manifest = tmp_path / "crates/check-q/Cargo.toml"
    text = manifest.read_text().replace('"=1.0.0"', '"1.0"').replace('"deny"', '"allow"')
    manifest.write_text(text.replace('"2024"', '"2021"'))
    subprocess.run(
        ["git", "rm", "-q", "--cached", "crates/check-q/Cargo.lock"], cwd=tmp_path, check=True
    )
    assert check_pins.problems(tmp_path) == [
        "crates/check-q/Cargo.lock: not committed",
        "crates/check-q: q = '1.0' is not pinned with =x.y.z",
        "crates/check-q: [workspace.package] differs from the root's",
        "crates/check-q: [workspace.lints] differs from the root's",
    ]


@pytest.mark.parametrize(
    ("file", "steps"), [("ci.yml", outside.CI_STEPS), ("weekly.yml", outside.WEEKLY_STEPS)]
)
def test_a_crate_outside_must_have_its_jobs(tmp_path, file, steps):
    """No step of the job may go missing, nor move to another job, nor the job itself."""
    repo_with_a_crate_outside(tmp_path)
    workflow = tmp_path / ".github/workflows" / file
    text = workflow.read_text()
    for step in (s.format(dir="crates/check-q") for s in steps):
        line = f"      - run: {step}\n"
        assert text.count(line) == 1
        workflow.write_text(text.replace(line, "") + line)
        assert outside.missing_jobs(tmp_path) == [f"{file}: job 'q' does not run `{step}`"]
    workflow.write_text(text.replace("  q:\n", "  r:\n"))
    assert outside.missing_jobs(tmp_path) == [
        f"{file}: no job 'q' for crates/check-q, which is outside the workspace"
    ]
