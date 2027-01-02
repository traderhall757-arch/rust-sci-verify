#!/usr/bin/env python3
"""Guardrail 9: a fix tested here is exactly the patch offered upstream.

A fix for a target crate lives in two places:

- `fixes/<crate>/NNNN-*.patch`: a `git format-patch` against the pinned
  release, ready to submit upstream (only with the owner's approval);
- `crates/<crate>-fix`: the patched items copied verbatim, so the harness can
  verify them against the reference data.

The fix crate declares the link in its Cargo.toml:

    [package.metadata.rsv.fix]
    upstream = "puruspe"
    patch = ["fixes/puruspe/0001-....patch", "fixes/puruspe/0002-....patch"]
    items = { "src/beta.rs" = ["betai", ...], "src/lib.rs" = ["EPS", ...] }

An item is a top-level fn, const, static, struct or enum, named as in the source
("betai", "EPS"), a method inside an impl block, named as
"impl <header> fn <method>" where `impl <header> {` is the block's first line
("impl ContinuousCDF<f64, f64> for Normal fn cdf"), or `impl <header>` alone if
a where clause follows on the next lines ("impl<T> Iterator for Iter<T> fn next"),
or a provided (default)
method of a trait, named as "trait <Trait> fn <method>"
("trait DiscreteCDF fn inverse_cdf"). Attributes and doc comments above an
item are not compared, so a fix crate may document a copy and mark it
`#[rustfmt::skip]`.

`patch` is one path or a list of paths; a list is a series, each patch made
on top of the previous ones (`git format-patch` of consecutive commits).

Optional keys say how the patched crate's own tests run:

    lock = "fixes/<crate>/Cargo.lock"   # for a release that ships none
    test_features = ["std"]             # features its tests need
    test_targets = ["--lib"]            # cargo's target options, to run a part
    drop_dev_dependencies = ["plot"]    # ones that the tests run here do not use, in case
                                        # they do not build in CI; needs a `lock` without them
    upstream_warnings = "reason"        # the published source has compiler warnings of its own,
                                        # which CI's `-D warnings` would make errors: report
                                        # them, and still run every test

The tests run with the Rust version of `rust-toolchain.toml`, not with the machine's
default one, whose new warnings would fail a published crate from one day to the next.

This script applies the patches in order to a copy of the pinned upstream
source (from `cargo metadata`), and checks that every listed item is identical,
character for character, in the patched file and in the fix crate. An item is
looked up in the fix crate's file of the same path as the upstream file, if
there is one, so that two files may hold items of the same name; otherwise in all
its sources together. With --run-tests it also runs the patched crate's own test suite,
which includes the regression tests that the patches add.

Some of those suites draw random numbers without a seed and judge a mean, so a
sound crate fails them now and then: `test_pareto_rvs` of scirs2-stats once in about
7,400 runs, and once on `main`. So that every run gives the same answer, the tests get
their seeds from `SEEDS` below instead of the operating system. Every test still
runs, with its own limits. This needs Linux; elsewhere the seeds stay random.

Usage: scripts/check_fixes.py [--run-tests]   (from the repository root)
"""

import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import tomllib
from pathlib import Path

ITEM = r"^(?:pub(?:\([\w ]+\))? )?(?:fn|const|static|struct|enum) {name}\b"
METHOD = r"^    (?:pub(?:\([\w ]+\))? )?fn {name}\b"
TRAIT = r"^(?:pub(?:\([\w ]+\))? )?trait {name}\b"


# A library that stands in front of the C library's `getrandom`, from which the
# crates `getrandom` 0.3 and 0.4 (and so `rand`) and the standard library take their
# seeds. Each thread, and so each test, gets the bytes 1, 1, 1, ... at its first
# call, 2, 2, 2, ... at its second, and so on, whatever the other threads do.
SEEDS = """
use std::cell::Cell;

thread_local!(static CALLS: Cell<u8> = const { Cell::new(0) });

#[unsafe(no_mangle)]
pub unsafe extern "C" fn getrandom(buffer: *mut u8, length: usize, _flags: u32) -> isize {
    let call = CALLS.get().wrapping_add(1);
    CALLS.set(call);
    if length > 0 {
        unsafe { buffer.write_bytes(call, length) };
    }
    length as isize
}
"""


def extract_item(source: str, name: str) -> str | None:
    """The text of the item `name` (see the module docs), from its first
    line to its closing line. None if absent."""
    if re.match(r"impl\b", name) and " fn " in name:
        header, method = name.rsplit(" fn ", 1)
        return extract_method(source, header, method)
    if name.startswith("trait ") and " fn " in name:
        trait, method = name.removeprefix("trait ").rsplit(" fn ", 1)
        return extract_trait_method(source, trait, method)
    return extract_top_level(source, name)


def extract_top_level(source: str, name: str) -> str | None:
    """The top-level fn/const/static/struct/enum `name`, from its first line to
    the closing `}` or `];` at column 0 (or the same line if it ends with
    `;`)."""
    lines = source.splitlines()
    start = re.compile(ITEM.format(name=re.escape(name)))
    for i, line in enumerate(lines):
        if not start.match(line):
            continue
        if line.rstrip().endswith(";"):
            return line
        for j in range(i + 1, len(lines)):
            if lines[j] in ("}", "];"):
                return "\n".join(lines[i : j + 1])
        return None
    return None


def extract_method(source: str, header: str, method: str) -> str | None:
    """The method `method` of the impl block whose first line is
    `<header> {` at column 0 (or `<header>`, before a where clause), from its first
    line to the closing `}` at column 4. The block ends at the next `}` at column 0."""
    lines = source.splitlines()
    start = re.compile(METHOD.format(name=re.escape(method)))
    for i, line in enumerate(lines):
        if line not in (header, f"{header} {{"):
            continue
        for j in range(i + 1, len(lines)):
            if lines[j] == "}":
                break
            if start.match(lines[j]):
                for k in range(j + 1, len(lines)):
                    if lines[k] == "    }":
                        return "\n".join(lines[j : k + 1])
                    if lines[k] == "}":
                        return None
                return None
    return None


def extract_trait_method(source: str, trait: str, method: str) -> str | None:
    """The method `method` of the trait `trait` (declared at column 0, its
    header on one or more lines), from its first line to the closing `}` at
    column 4, or its one line if it has no body. The trait ends at the next
    `}` at column 0."""
    lines = source.splitlines()
    head = re.compile(TRAIT.format(name=re.escape(trait)))
    start = re.compile(METHOD.format(name=re.escape(method)))
    for i, line in enumerate(lines):
        if not head.match(line):
            continue
        for j in range(i + 1, len(lines)):
            if lines[j] == "}":
                break
            if start.match(lines[j]):
                if lines[j].rstrip().endswith(";"):
                    return lines[j]
                for k in range(j + 1, len(lines)):
                    if lines[k] == "    }":
                        return "\n".join(lines[j : k + 1])
                    if lines[k] == "}":
                        return None
                return None
    return None


def fix_crates(root: Path) -> list[tuple[str, Path, dict]]:
    """(package name, crate dir, fix metadata) for every workspace fix crate."""
    members = tomllib.loads((root / "Cargo.toml").read_text())["workspace"]["members"]
    out = []
    for m in members:
        package = tomllib.loads((root / m / "Cargo.toml").read_text())["package"]
        fix = package.get("metadata", {}).get("rsv", {}).get("fix")
        if fix is not None:
            out.append((package["name"], root / m, fix))
    return out


def upstream_dirs(root: Path) -> dict[str, Path]:
    """Source directory of every registry package in the locked dependency graph."""
    meta = subprocess.run(
        ["cargo", "metadata", "--format-version", "1", "--locked"],
        cwd=root,
        capture_output=True,
        text=True,
        check=True,
    )
    return {
        p["name"]: Path(p["manifest_path"]).parent
        for p in json.loads(meta.stdout)["packages"]
        if (p.get("source") or "").startswith("registry+")
    }


def patch_list(fix: dict) -> list[str]:
    """The fix crate's patches, in the order they apply."""
    patch = fix["patch"]
    return [patch] if isinstance(patch, str) else list(patch)


def apply_patches(upstream: Path, root: Path, patches: list[str], dest: Path) -> str | None:
    """Copies `upstream` to `dest` and applies `patches` (paths relative to
    `root`) in order; an error message naming the first that fails."""
    shutil.copytree(upstream, dest)
    for patch in patches:
        out = subprocess.run(
            ["git", "apply", "--whitespace=nowarn", str(root / patch)],
            cwd=dest,
            capture_output=True,
            text=True,
            check=False,
        )
        if out.returncode != 0:
            return f"{patch} does not apply: {out.stderr.strip()}"
    return None


def drop_dev_dependencies(manifest: str, names: list[str]) -> str:
    """`manifest` (as published by cargo, one table per dependency) without the
    `[dev-dependencies.<name>]` table of each name; an error if one has none."""
    for name in names:
        table = re.compile(
            rf"^\[dev-dependencies\.{re.escape(name)}\]\n(?:(?!\[).*\n?)*", re.MULTILINE
        )
        manifest, count = table.subn("", manifest)
        if count != 1:
            raise ValueError(f"no [dev-dependencies.{name}] table")
    return manifest


def test_command(fix: dict) -> list[str]:
    """The command that runs the patched crate's own tests, always with the
    versions of a lock file: all of them unless `test_targets` names a part."""
    features = fix.get("test_features", [])
    extra = ["--features", ",".join(features)] if features else []
    return ["cargo", "test", "-q", "--locked", *fix.get("test_targets", []), *extra]


def toolchain(root: Path) -> dict[str, str]:
    """The environment variable with which rustup uses this repository's Rust version
    outside of it, or nothing without a `rust-toolchain.toml`."""
    file = root / "rust-toolchain.toml"
    if not file.exists():
        return {}
    return {"RUSTUP_TOOLCHAIN": tomllib.loads(file.read_text())["toolchain"]["channel"]}


def rustflags(fix: dict, flags: str) -> dict[str, str]:
    """`RUSTFLAGS` for the tests: `flags` as they are, unless the fix crate says that the
    published source has warnings of its own (`upstream_warnings`, a reason)."""
    if fix.get("upstream_warnings", "").strip():
        return {"RUSTFLAGS": f"{flags} --cap-lints=warn".strip()}
    return {"RUSTFLAGS": flags} if flags else {}


def fixed_seeds(build_dir: Path) -> dict[str, str]:
    """Builds `SEEDS` in `build_dir`; the environment variable with which cargo
    puts it in front of the C library in the test programs, and only there.
    Empty where the system is not Linux."""
    if not sys.platform.startswith("linux"):
        return {}
    source, library = build_dir / "seeds.rs", build_dir / "libseeds.so"
    source.write_text(SEEDS)
    options = ["--edition", "2024", "--crate-type", "cdylib", "-o", str(library)]
    subprocess.run(["rustc", *options, str(source)], check=True)
    version = subprocess.run(["rustc", "-vV"], capture_output=True, text=True, check=True)
    host = re.search(r"^host: (.+)$", version.stdout, re.MULTILINE)[1]
    runner = f"CARGO_TARGET_{host.upper().replace('-', '_')}_RUNNER"
    return {runner: f"env LD_PRELOAD={library}"}


def compare(patched: Path, crate_dir: Path, items: dict[str, list[str]], label: str) -> list[str]:
    """Problems where a listed item differs between `patched` and the fix
    crate in `crate_dir`: in its file of the same path if it has one, else in
    all its sources together."""
    found = []
    sources = "\n".join(p.read_text() for p in sorted((crate_dir / "src").rglob("*.rs")))
    for rel, names in items.items():
        upstream_source = (patched / rel).read_text()
        same_path = crate_dir / rel
        copy_source = same_path.read_text() if same_path.is_file() else sources
        for name in names:
            want = extract_item(upstream_source, name)
            got = extract_item(copy_source, name)
            if want is None:
                found.append(f"{label}: {name} not found in patched {rel}")
            elif got is None:
                found.append(f"{label}: {name} not found in the fix crate")
            elif got != want:
                found.append(f"{label}: {name} differs from patched {rel}")
    return found


def problems(root: Path, upstreams: dict[str, Path], run_tests: bool) -> list[str]:
    found = []
    for name, crate_dir, fix in fix_crates(root):
        upstream = upstreams.get(fix["upstream"])
        if upstream is None:
            found.append(f"{name}: upstream crate {fix['upstream']!r} is not a locked dependency")
            continue
        with tempfile.TemporaryDirectory() as tmp:
            patched = Path(tmp) / "patched"
            error = apply_patches(upstream, root, patch_list(fix), patched)
            if error is not None:
                found.append(f"{name}: {error}")
                continue
            found += compare(patched, crate_dir, fix["items"], name)
            if run_tests:
                manifest = patched / "Cargo.toml"
                dropped = fix.get("drop_dev_dependencies", [])
                manifest.write_text(drop_dev_dependencies(manifest.read_text(), dropped))
                if "lock" in fix:
                    shutil.copy(root / fix["lock"], patched / "Cargo.lock")
                tests = subprocess.run(
                    test_command(fix),
                    cwd=patched,
                    env=os.environ
                    | fixed_seeds(Path(tmp))
                    | toolchain(root)
                    | rustflags(fix, os.environ.get("RUSTFLAGS", "")),
                    capture_output=True,
                    text=True,
                    check=False,
                )
                if tests.returncode != 0:
                    tail = "\n".join(
                        tests.stdout.splitlines()[-20:] + tests.stderr.splitlines()[-20:]
                    )
                    found.append(f"{name}: patched upstream tests fail:\n{tail}")
    return found


def main(argv: list[str]) -> int:
    root = Path(__file__).resolve().parent.parent
    found = problems(root, upstream_dirs(root), run_tests="--run-tests" in argv)
    for p in found:
        print(p)
    print(f"fix/patch check: {len(found)} problem(s)")
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
