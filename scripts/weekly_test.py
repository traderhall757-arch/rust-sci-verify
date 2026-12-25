#!/usr/bin/env python3
"""Weekly job only: build and run every check, also when some do not build.

`cargo test` stops at the first crate that does not compile, so one new
release with a changed interface would hide the results of all the others.
This script

1. removes the committed reports from the working copy, so that every report
   there afterwards comes from this run;
2. builds all tests with `--keep-going`. A workspace crate whose test programs
   are not all there afterwards was *not built*, whatever the reason (its own
   code, a fix crate, or the new release itself);
3. runs `cargo test --no-fail-fast` on the rest.

Writes {"status": exit status of cargo test, "not_built": [crates],
"errors": {package: first error}} as JSON, and the output of cargo test.
Exits 0 unless cargo itself cannot run: weekly_compare.py judges the results.

Usage: scripts/weekly_test.py OUT_JSON OUT_LOG   (from the repository root)
"""

import json
import subprocess
import sys
from pathlib import Path

LINES = 15


def parse(messages: str) -> tuple[set[tuple[str, str]], dict[str, str]]:
    """From cargo's JSON messages: the test programs built, as (package id,
    target name), and the first error of each package that has one."""
    built, errors = set(), {}
    for line in messages.splitlines():
        m = json.loads(line)
        if m["reason"] == "compiler-artifact" and m["profile"]["test"]:
            built.add((m["package_id"], m["target"]["name"]))
        elif m["reason"] == "compiler-message" and m["message"]["level"] == "error":
            errors.setdefault(m["package_id"], m["message"]["rendered"])
    return built, errors


def not_built(metadata: dict, built: set[tuple[str, str]]) -> list[str]:
    """The workspace crates that lack one of their test programs."""
    return sorted(
        p["name"]
        for p in metadata["packages"]
        if p["id"] in metadata["workspace_members"]
        and any(t["test"] and (p["id"], t["name"]) not in built for t in p["targets"])
    )


def first_errors(metadata: dict, errors: dict[str, str], stderr: str) -> dict[str, str]:
    """`name version` -> the first lines of its first error; if no compiler
    message explains the failure, the end of cargo's own output."""
    names = {p["id"]: f"{p['name']} {p['version']}" for p in metadata["packages"]}
    out = {names[i]: "\n".join(e.strip().splitlines()[:LINES]) for i, e in sorted(errors.items())}
    return out or {"cargo": "\n".join(stderr.strip().splitlines()[-LINES:])}


def main(argv: list[str]) -> int:
    root = Path(__file__).resolve().parent.parent
    for report in (root / "reports").glob("*.md"):
        report.unlink()
    metadata = json.loads(
        subprocess.run(
            ["cargo", "metadata", "--format-version=1"],
            cwd=root,
            stdout=subprocess.PIPE,
            check=True,
        ).stdout
    )
    build = subprocess.run(
        ["cargo", "build", "-q", "--workspace", "--tests", "--keep-going", "--message-format=json"],
        cwd=root,
        capture_output=True,
        text=True,
        check=False,
    )
    built, errors = parse(build.stdout)
    missing = not_built(metadata, built)
    skip = [arg for name in missing for arg in ("--exclude", name)]
    with Path(argv[1]).open("w") as log:
        tests = subprocess.run(
            ["cargo", "test", "-q", "--no-fail-fast", "--workspace", *skip],
            cwd=root,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=False,
        )
    result = {
        "status": tests.returncode,
        "not_built": missing,
        "errors": first_errors(metadata, errors, build.stderr) if missing else {},
    }
    Path(argv[0]).write_text(json.dumps(result, indent=1) + "\n")
    print(f"weekly test: cargo test exit {tests.returncode}; not built: {missing or 'none'}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
