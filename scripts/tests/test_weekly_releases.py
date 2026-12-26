"""Tests for the weekly job's own steps: trying new releases (relax_pins.py) and
running the checks that build (weekly_test.py)."""

import json
import tomllib
from pathlib import Path

import outside
import pytest
import relax_pins
import weekly_test

ROOT = Path(__file__).resolve().parent.parent.parent
# Also the crates outside the workspace: each has a weekly job of its own.
MEMBERS = outside.members(ROOT) + outside.outside(ROOT)
MANIFESTS = {m: (ROOT / m / "Cargo.toml").read_text() for m in MEMBERS}


def without_requirements(manifest: dict) -> dict:
    """The manifest with the version of every crates.io dependency blanked."""
    for section in ("dependencies", "dev-dependencies"):
        for name, spec in manifest.get(section, {}).items():
            if isinstance(spec, str):
                manifest[section][name] = {}
            else:
                spec.pop("version", None)
    return manifest


def test_no_checked_crate_is_skipped():
    """On the committed manifests: every check crate has a target, and after
    loosening no manifest that uses a checked crate still limits its version."""
    checks = [m for m in MEMBERS if Path(m).name.startswith("check-")]
    targets = {}
    for m in MEMBERS:
        manifest = tomllib.loads(MANIFESTS[m])
        role = manifest["package"].get("metadata", {}).get("rsv", {}).get("role")
        assert (m in checks) == (role == "check"), m
        if m in checks:
            targets[m] = relax_pins.target(manifest)
    assert checks and None not in targets.values()
    limited = [
        f"{m}: {name} = {requirement!r}"
        for m in MEMBERS
        for name, requirement in relax_pins.requirements(
            tomllib.loads(relax_pins.loosen(MANIFESTS[m]))
        ).items()
        if name in targets.values() and requirement != relax_pins.ANY
    ]
    assert limited == []


def test_loosening_changes_only_version_requirements():
    for m, text in MANIFESTS.items():
        before, after = tomllib.loads(text), tomllib.loads(relax_pins.loosen(text))
        assert without_requirements(before) == without_requirements(after), m


CHECK = """[package]
name = "check-some-crate"
[dev-dependencies]
harness.workspace = true
some_crate = { version = "=0.4.1", features = ["std"] }
arrays = "=0.33.3"
extra = "=1.0.0"
[package.metadata.rsv]
role = "check"
"""
FIX = """[package]
name = "some-crate-fix"
[dependencies]
some_crate = "0.4.1"
arrays = { version = "=0.33.3" }
[package.metadata.rsv]
role = "implementation"
[package.metadata.rsv.fix]
upstream = "some_crate"
"""


def test_target():
    def of(text: str) -> str | None:
        return relax_pins.target(tomllib.loads(text))

    assert of(CHECK) == "some_crate"
    assert of(CHECK.replace("check-some-crate", "check-some-crate-fix")) == "some_crate"
    assert of(FIX) == "some_crate"
    assert of(FIX.replace("some_crate = ", "other = ")) is None  # a fix that stands on its own
    assert of('[package]\nname = "harness"\nmetadata.rsv.role = "harness"\n') is None
    with pytest.raises(ValueError, match="check-some-crate: no dependency"):
        of(CHECK.replace("some_crate = ", "other = "))


def test_loosen_and_align():
    loose = relax_pins.loosen(CHECK)
    assert 'some_crate = { version = "*", features = ["std"] }\narrays = "*"\n' in loose
    assert "harness.workspace = true" in loose
    aligned = relax_pins.align(loose, CHECK, {"arrays": "0.34.0", "other": "9.0.0"})
    assert 'some_crate = { version = "*", features = ["std"] }\n' in aligned
    assert 'arrays = "=0.34.0"\nextra = "=1.0.0"\n' in aligned
    assert relax_pins.requirements(tomllib.loads(relax_pins.loosen(FIX))) == {
        "some_crate": "*",
        "arrays": "*",
    }
    alone = FIX.replace("some_crate = ", "other = ")
    assert relax_pins.loosen(alone) == alone


def test_a_pin_that_cannot_be_rewritten_is_an_error():
    table = CHECK.replace('arrays = "=0.33.3"\n', "").replace(
        "[package.metadata.rsv]",
        '[dev-dependencies.arrays]\nversion = "=0.33.3"\n[package.metadata.rsv]',
    )
    with pytest.raises(ValueError, match="cannot rewrite the version requirement of arrays"):
        relax_pins.loosen(table)


def test_resolved():
    def package(id_: str, name: str, version: str) -> dict:
        return {"id": id_, "name": name, "version": version}

    metadata = {
        "packages": [
            package("w", "check-a", "0.1.0"),
            package("a", "a", "2.0.0"),
            package("n1", "nd", "0.16.0"),
            package("n2", "nd", "0.17.0"),
        ],
        "workspace_members": ["w"],
        "resolve": {
            "nodes": [
                {"id": "w", "dependencies": ["a", "n2"]},
                {"id": "a", "dependencies": ["n1"]},
                {"id": "n1", "dependencies": []},
                {"id": "n2", "dependencies": []},
            ]
        },
    }
    assert relax_pins.resolved(metadata) == {
        "check-a": {"a": ("2.0.0", {"nd": "0.16.0"}), "nd": ("0.17.0", {})}
    }


def test_newest():
    def line(vers: str, **more) -> str:
        return json.dumps({"vers": vers, "yanked": False, **more})

    index = "\n".join(
        [
            line("0.9.0"),
            line("0.10.0", rust_version="1.99"),
            line("0.11.0-rc.1"),
            line("0.12.0", yanked=True),
        ]
    )
    assert relax_pins.newest(index) == ("0.10.0", "1.99")
    assert relax_pins.newest(line("1.0.0") + "\n" + line("1.1.0+upstream.2")) == (
        "1.1.0+upstream.2",
        None,
    )


def test_index_url():
    base = "https://index.crates.io/"
    assert relax_pins.index_url("x") == base + "1/x"
    assert relax_pins.index_url("ab") == base + "2/ab"
    assert relax_pins.index_url("xsf") == base + "3/x/xsf"
    assert relax_pins.index_url("Statrs") == base + "st/at/statrs"


def artifact(package: str, target: str, test: bool) -> dict:
    return {
        "reason": "compiler-artifact",
        "package_id": package,
        "target": {"name": target},
        "profile": {"test": test},
    }


def message(package: str, level: str, text: str) -> dict:
    return {
        "reason": "compiler-message",
        "package_id": package,
        "message": {"level": level, "rendered": text},
    }


def test_checks_that_do_not_build():
    """`a` builds; `b` needs `dep`, which does not compile; `c`'s second test
    program is missing."""
    metadata = {
        "workspace_members": ["a", "b", "c"],
        "packages": [
            {"id": "a", "name": "check-a", "version": "0.1.0", "targets": [target("a")]},
            {"id": "b", "name": "check-b", "version": "0.1.0", "targets": [target("b")]},
            {
                "id": "c",
                "name": "check-c",
                "version": "0.1.0",
                "targets": [target("c"), target("extra"), target("no-tests", test=False)],
            },
            {"id": "dep", "name": "dep", "version": "3.0.0", "targets": [target("dep")]},
        ],
    }
    messages = [
        artifact("a", "a", True),
        artifact("b", "b", False),
        artifact("c", "c", True),
        message("dep", "warning", "warning: w"),
        message("dep", "error", "\n".join(f"line {i}" for i in range(40))),
        message("dep", "error", "a second error"),
        {"reason": "build-finished", "success": False},
    ]
    built, errors = weekly_test.parse("\n".join(json.dumps(m) for m in messages))
    assert built == {("a", "a"), ("c", "c")}
    assert weekly_test.not_built(metadata, built) == ["check-b", "check-c"]
    first = weekly_test.first_errors(metadata, errors, "unused")
    assert list(first) == ["dep 3.0.0"]
    assert first["dep 3.0.0"].splitlines() == [f"line {i}" for i in range(weekly_test.LINES)]
    assert weekly_test.first_errors(metadata, {}, "x\nbuild script failed") == {
        "cargo": "x\nbuild script failed"
    }


def test_a_run_removes_only_the_reports_it_writes(tmp_path):
    """The workspace's run and that of the crate outside it share `reports/`."""
    (tmp_path / "Cargo.toml").write_text('[workspace]\nmembers = []\nexclude = ["c/check-q"]\n')
    (tmp_path / "reports").mkdir()
    for name in ("p-1.0.0.md", "q-2.0.0.md", "quad-1.0.0.md"):
        (tmp_path / "reports" / name).write_text("")

    def own(crate_dir: str | None) -> list[str]:
        return [r.name for r in weekly_test.own_reports(tmp_path, crate_dir)]

    assert own(None) == ["p-1.0.0.md", "quad-1.0.0.md"]
    assert own("c/check-q") == ["q-2.0.0.md"]


def target(name: str, test: bool = True) -> dict:
    return {"name": name, "test": test}
