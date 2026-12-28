"""Tests for the weekly mutation run: how it is split and put together again."""

import json
import subprocess
import tomllib
from pathlib import Path

import pytest
import weekly_mutants as wm

ROOT = Path(__file__).resolve().parents[2]


def mutant(name: str, package: str = "a-fix") -> dict:
    return {"name": name, "package": package}


def shard(package: str, k_of_n: str, mutants: dict[str, str]) -> dict:
    timing = {"tests": [package], "baseline_secs": 1.0, "mutants": len(mutants), "secs": 90}
    return {
        "package": package,
        "shard": k_of_n,
        "passes": [timing],
        "mutants": mutants,
        "unviable": {name: "E0277: no" for name, s in mutants.items() if s == wm.UNVIABLE},
    }


def test_plan_covers_every_package_with_enough_shards(monkeypatch):
    monkeypatch.setattr(wm, "SHARD_SIZE", 2)
    mutants = [mutant(f"m{i}") for i in range(5)] + [mutant(f"h{i}", "harness") for i in range(2)]
    assert wm.plan(mutants) == [
        {"package": "a-fix", "shard": "0/3"},
        {"package": "a-fix", "shard": "1/3"},
        {"package": "a-fix", "shard": "2/3"},
        {"package": "harness", "shard": "0/1"},
    ]


def package(name: str, *deps: str) -> dict:
    return {"name": name, "dependencies": [{"name": d} for d in deps]}


PACKAGES = [
    package("harness"),
    package("integrands"),
    package("a-fix"),
    package("check-a", "harness", "a-fix"),
    package("check-b", "harness", "integrands"),
    package("check-statrs", "harness", "integrands"),
]


def test_passes():
    assert wm.passes(PACKAGES, "harness") == [
        ["harness"],
        ["check-a", "check-b"],
        ["check-statrs"],
    ]
    assert wm.passes(PACKAGES, "integrands") == [["check-b", "integrands"], ["check-statrs"]]
    assert wm.passes(PACKAGES, "a-fix") == [["a-fix", "check-a"]]
    assert wm.passes(PACKAGES, "check-a") == [["check-a"]]


def test_the_passes_run_every_test_that_links_the_mutated_package():
    """Checked on the real workspace, against Cargo's own dependency tree."""
    packages = wm.workspace_packages()
    names = {p["name"] for p in packages}
    for name in names:
        tree = subprocess.run(
            ["cargo", "tree", "--workspace", "--locked", "--invert", name]
            + ["--edges=all", "--prefix=none", "--format={p}", "--no-dedupe"],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=True,
        ).stdout
        linking = {line.split()[0] for line in tree.splitlines() if line} & names
        tested = [t for tests in wm.passes(packages, name) for t in tests]
        assert sorted(tested) == sorted(linking), name


def test_time_limit():
    assert wm.time_limit(0.2) == 30
    assert wm.time_limit(100.1) == 301


def test_summaries_reads_cargo_mutants_outcomes():
    one = {"scenario": {"Mutant": {"name": "m"}}, "summary": wm.CAUGHT}
    assert wm.summaries({"outcomes": [{"scenario": "Baseline"}, one]}) == {"m": wm.CAUGHT}
    with pytest.raises(ValueError, match="two mutants"):
        wm.summaries({"outcomes": [one, one]})


def test_combine_keeps_what_was_caught_and_updates_the_survivors():
    before = {"a": wm.CAUGHT, "b": wm.MISSED, "c": wm.TIMEOUT, "d": wm.UNVIABLE, "e": wm.TIMEOUT}
    after = {"b": wm.CAUGHT, "c": wm.MISSED, "e": wm.CAUGHT}
    assert wm.combine(before, after) == {
        "a": wm.CAUGHT,
        "b": wm.CAUGHT,
        "c": wm.TIMEOUT,
        "d": wm.UNVIABLE,
        "e": wm.CAUGHT,
    }


def test_combine_refuses_a_pass_that_tried_other_mutants():
    before = {"a": wm.CAUGHT, "b": wm.MISSED, "c": wm.MISSED}
    for after in ({"b": wm.CAUGHT}, dict.fromkeys("abc", wm.CAUGHT)):
        with pytest.raises(ValueError, match="not the 2 survivors"):
            wm.combine(before, after)


def fake_run(monkeypatch, results: list[dict[str, str]]) -> list[tuple]:
    """Replaces cargo: each cargo-mutants call gives the next of `results`."""
    calls = []

    def cargo_mutants(selection, tests, limit, out):
        calls.append((selection, tests, limit, out.name))
        found = results[len(calls) - 1]
        return found, {name: "E0277: no" for name, s in found.items() if s == wm.UNVIABLE}

    monkeypatch.setattr(wm, "workspace_packages", lambda: PACKAGES)
    monkeypatch.setattr(wm, "baseline", lambda tests: 20.0)
    monkeypatch.setattr(wm, "cargo_mutants", cargo_mutants)
    return calls


def test_run_gives_only_the_survivors_to_the_next_pass(monkeypatch, tmp_path):
    first = {"a.rs:1:2: x + y": wm.MISSED, "b": wm.CAUGHT, "c": wm.UNVIABLE}
    calls = fake_run(monkeypatch, [first, {"a.rs:1:2: x + y": wm.CAUGHT}])
    result = wm.run("harness", "0/3", tmp_path / "out.json")
    assert calls == [
        (["--package=harness", "--shard=0/3", "--sharding=round-robin"], ["harness"], 60, "pass-1"),
        (
            ["--package=harness", r"--re=^a\.rs:1:2:\ x\ \+\ y$"],
            ["check-a", "check-b"],
            60,
            "pass-2",
        ),
    ]
    assert result["mutants"] == {"a.rs:1:2: x + y": wm.CAUGHT, "b": wm.CAUGHT, "c": wm.UNVIABLE}
    assert [p["mutants"] for p in result["passes"]] == [3, 1]
    assert result["unviable"] == {"c": "E0277: no"}


def test_run_stops_when_the_unchanged_code_fails(monkeypatch, tmp_path):
    fake_run(monkeypatch, [])

    def failing(tests):
        raise subprocess.CalledProcessError(101, "cargo test")

    monkeypatch.setattr(wm, "baseline", failing)
    out = tmp_path / "out.json"
    with pytest.raises(subprocess.CalledProcessError):
        wm.main(["run", "a-fix", "0/1", str(out)])
    assert not out.exists()


def test_cargo_mutants_errors_are_not_results(monkeypatch, tmp_path):
    codes = iter([4, 2])
    monkeypatch.setattr(
        wm.subprocess, "run", lambda *a, **k: subprocess.CompletedProcess(a, next(codes))
    )
    with pytest.raises(RuntimeError, match="status 4"):
        wm.cargo_mutants([], ["a"], 30, tmp_path)
    (tmp_path / "mutants.out/log").mkdir(parents=True)
    (tmp_path / "mutants.out/log/b.log").write_text("error[E0308]: mismatched types\n")
    outcomes = [
        {"scenario": "Baseline", "summary": "Success", "log_path": "log/none.log"},
        {"scenario": {"Mutant": {"name": "a"}}, "summary": wm.MISSED, "log_path": "log/none.log"},
        {"scenario": {"Mutant": {"name": "b"}}, "summary": wm.UNVIABLE, "log_path": "log/b.log"},
    ]
    (tmp_path / "mutants.out/outcomes.json").write_text(json.dumps({"outcomes": outcomes}))
    assert wm.cargo_mutants([], ["a"], 30, tmp_path) == (
        {"a": wm.MISSED, "b": wm.UNVIABLE},
        {"b": "E0308: mismatched types"},
    )


@pytest.mark.parametrize(
    ("log", "reason"),
    [
        (
            "warning: x\n\x1b[1m\x1b[91merror[E0277]\x1b[0m\x1b[1m: no `A` for `B`\x1b[0m\n"
            + "error[E0308]: mismatched types\n",
            "E0277: no `_` for `_`",
        ),
        ("error: unused variable: `x`\nerror: could not compile `a`\n", "unused variable: `_`"),
        ("warning: unused variable: `x`\n", "no compiler error in the log"),
    ],
)
def test_why_unviable_is_the_first_compiler_error(log, reason):
    assert wm.why_unviable(log) == reason


def test_our_lints_do_not_stop_mutants_from_compiling():
    """A mutant that empties a function leaves unused arguments, an error under our lints."""
    config = tomllib.loads((ROOT / ".cargo/mutants.toml").read_text())
    assert config["cap_lints"] is True


MUTANTS = [mutant("m0"), mutant("m1"), mutant("h", "harness")]
SHARDS = [
    shard("a-fix", "0/1", {"m0": wm.CAUGHT, "m1": wm.UNVIABLE}),
    shard("harness", "0/1", {"h": wm.CAUGHT}),
]


def report(mutants, shards):
    outcomes, problems = wm.merge(mutants, wm.plan(mutants), shards)
    return wm.report(outcomes, problems, shards, min_score=95)


def test_a_complete_run_gives_one_score():
    text, status = report(MUTANTS, SHARDS)
    assert status == 0
    assert "**Mutation score: 100.0%** (2 caught of 2 testable mutants)" in text
    assert "| harness | 0/1 | 1 | 2 (1) |" in text
    assert "| E0277: no | 1 | `m1` |" in text


def test_a_low_score_fails():
    low = [SHARDS[0], shard("harness", "0/1", {"h": wm.TIMEOUT})]
    text, status = report(MUTANTS, low)
    assert status == 1
    assert "mutation score 50.0% is below 95%" in text
    assert "- `h`" in text


@pytest.mark.parametrize(
    ("mutants", "shards", "reason"),
    [
        (MUTANTS, SHARDS[:1], "no result from shard 0/1 of `harness`"),
        (MUTANTS, SHARDS[:1], "1 of 3 mutants were not tried"),
        (MUTANTS, [], "3 of 3 mutants were not tried"),
        (
            MUTANTS,
            [SHARDS[1], shard("a-fix", "0/1", {"m0": wm.CAUGHT})],
            "1 of 3 mutants were not tried",
        ),
        (MUTANTS, [*SHARDS, SHARDS[1]], "1 results are for mutants tried twice"),
        (MUTANTS[1:], SHARDS, "1 results are for mutants tried twice or not in the list"),
        (
            MUTANTS,
            [SHARDS[0], shard("harness", "0/1", {"h": "Failure"})],
            "`h` ended as Failure",
        ),
        ([], [], "the list of mutants is empty"),
    ],
)
def test_an_incomplete_run_has_no_score(mutants, shards, reason):
    text, status = report(mutants, shards)
    assert status == 1
    assert "the run is incomplete, so it has no score" in text
    assert reason in text
    assert "Mutation score:" not in text


def test_main_plan_and_merge(tmp_path, capsys):
    planned = tmp_path / "planned.json"
    planned.write_text(json.dumps(MUTANTS))
    assert wm.main(["plan", str(planned)]) == 0
    assert json.loads(capsys.readouterr().out) == wm.plan(MUTANTS)
    results = tmp_path / "shards"
    for i, s in enumerate(SHARDS):
        (results / f"mutants-shard-{i}").mkdir(parents=True)
        (results / f"mutants-shard-{i}/shard-{i}.json").write_text(json.dumps(s))
    merge = ["merge", str(planned), str(results), "--min-score", "95"]
    assert wm.main(merge) == 0
    assert "100.0%" in capsys.readouterr().out
    (results / "mutants-shard-1/shard-1.json").unlink()
    assert wm.main(merge) == 1
    assert "no score" in capsys.readouterr().out
