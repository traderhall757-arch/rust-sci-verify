"""The check crates outside the workspace: the root Cargo.toml's `exclude` list.

Each is a workspace of its own with its own Cargo.lock, because it needs something that
the normal build must not (check-splinify: a Fortran compiler). The guardrails that only
read files (check_pins.py, check_api_tests.py) cover them with the members. Those that
compile leave them out, and the crate's own jobs run them: every excluded crate must have
one job in ci.yml and one in weekly.yml, named after the crate it checks
(`missing_jobs`, part of check_pins.py), so none can be left out unnoticed.
"""

import re
import tomllib
from pathlib import Path


def members(root: Path) -> list[str]:
    """The crates of the workspace, as directories relative to `root`."""
    return tomllib.loads((root / "Cargo.toml").read_text())["workspace"]["members"]


def outside(root: Path) -> list[str]:
    """The crates outside it."""
    return tomllib.loads((root / "Cargo.toml").read_text())["workspace"].get("exclude", [])


def report_prefix(crate_dir: str) -> str:
    """crates/check-splinify -> "splinify-", the start of its report's file name."""
    return Path(crate_dir).name.removeprefix("check-") + "-"


# What each job must run; {dir} is the crate's directory.
CI_STEPS = (
    "cargo fmt --manifest-path {dir}/Cargo.toml --check",
    "cargo clippy -q --manifest-path {dir}/Cargo.toml --all-targets --locked -- -D warnings",
    "cargo test -q --manifest-path {dir}/Cargo.toml --locked",
    "git diff --exit-code --stat -- reports/",
    "cargo llvm-cov -q --manifest-path {dir}/Cargo.toml --locked --summary-only --fail-under-lines 90",
    "python3 scripts/check_orphans.py {dir}",
)
WEEKLY_STEPS = (
    "scripts/relax_pins.py {dir} ",
    "scripts/weekly_test.py {dir} ",
    "scripts/weekly_compare.py ",
)


def job(workflow: str, name: str) -> str | None:
    """The text of the job `name` (two spaces of indentation, as in our workflows)."""
    found = re.search(rf"^  {re.escape(name)}:\n((?:    .*\n|\n)+)", workflow, re.MULTILINE)
    return found and found[1]


def missing_jobs(root: Path) -> list[str]:
    """The jobs, and the steps in them, that a crate outside the workspace lacks."""
    found = []
    for crate_dir in outside(root):
        name = report_prefix(crate_dir).removesuffix("-")
        for file, steps in (("ci.yml", CI_STEPS), ("weekly.yml", WEEKLY_STEPS)):
            text = job((root / ".github/workflows" / file).read_text(), name)
            if text is None:
                found.append(
                    f"{file}: no job {name!r} for {crate_dir}, which is outside the workspace"
                )
                continue
            for step in steps:
                if step.format(dir=crate_dir) not in text:
                    found.append(
                        f"{file}: job {name!r} does not run `{step.format(dir=crate_dir)}`"
                    )
    return found
