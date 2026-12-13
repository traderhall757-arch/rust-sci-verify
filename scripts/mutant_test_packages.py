"""Choose the packages whose tests run for each mutant of a pull request.

Usage: mutant_test_packages.py PR_DIFF   (from the repository root)

Prints a comma-separated package list for `cargo mutants --test-package`:
every workspace package with a changed `.rs` file in the diff, and every
workspace package that depends on one of them (any kind of dependency). A
mutant can only be caught by tests that link the mutated code, so the other
packages' tests cannot catch it; running them only spends the 20 s each
mutant gets.

`check-statrs` is always left out: its one test checks all of statrs and takes
about 7 minutes, so every mutant that reaches it times out whatever it does.
The statrs fix is checked in `check-statrs-fix` instead. Prints every package
but `check-statrs` if the diff names no other package (nothing is narrowed
then).

The weekly full run tests every mutant with the whole workspace and is not
affected.
"""

import json
import re
import subprocess
import sys
from pathlib import Path

SLOW = {"check-statrs"}
FILE = re.compile(r"^\+\+\+ b/(\S+\.rs)$", re.MULTILINE)


def changed_files(diff: str) -> list[str]:
    return FILE.findall(diff)


def select(packages: list[dict], root: Path, files: list[str]) -> list[str]:
    """packages: `cargo metadata --no-deps` entries (name, manifest_path, dependencies)."""
    dirs = {p["name"]: Path(p["manifest_path"]).parent.resolve() for p in packages}
    changed = set()
    for f in files:
        path = (root / f).resolve()
        for name, d in dirs.items():
            if d in path.parents:
                changed.add(name)
    if not changed:
        chosen = set(dirs)
    else:
        chosen = set(changed)
        for p in packages:
            if any(dep["name"] in changed for dep in p["dependencies"]):
                chosen.add(p["name"])
    return sorted((chosen - SLOW) or (set(dirs) - SLOW))


def main(argv: list[str]) -> int:
    root = Path.cwd()
    meta = subprocess.run(
        ["cargo", "metadata", "--no-deps", "--format-version", "1", "--locked"],
        capture_output=True,
        text=True,
        check=True,
    )
    packages = json.loads(meta.stdout)["packages"]
    files = changed_files(Path(argv[1]).read_text())
    print(",".join(select(packages, root, files)))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
