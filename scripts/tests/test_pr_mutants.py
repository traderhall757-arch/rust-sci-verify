"""Tests for the mutation check of a pull request: how it is split and judged."""

import json
import re
import subprocess
from pathlib import Path

import pr_mutants as pm
import pytest
import weekly_mutants as wm

ROOT = Path(__file__).resolve().parents[2]


def shard(k_of_n: str, mutants: dict[str, str]) -> dict:
    timing = {"tests": ["a-fix"], "baseline_secs": 1.0, "mutants": len(mutants), "secs": 90}
    unviable = {name: "E0277: no" for name, s in mutants.items() if s == wm.UNVIABLE}
    return {
        "package": pm.WHAT,
        "shard": k_of_n,
        "passes": [timing],
        "mutants": mutants,
        "unviable": unviable,
    }


def planned(*names: str, rust_changed: bool = True) -> dict:
    mutants = [{"name": n, "package": "a-fix"} for n in names]
    return {"rust_changed": rust_changed, "mutants": mutants}


@pytest.mark.parametrize(
    ("count", "shards"), [(0, 0), (1, 1), (20, 1), (21, 2), (240, 12), (241, 12), (5000, 12)]
)
def test_plan_has_few_shards_for_few_mutants_and_a_limit(count, shards):
    assert [p["shard"] for p in pm.plan(count)] == [f"{k}/{shards}" for k in range(shards)]


def fake_cargo(monkeypatch, stdout: str = "", returncode: int = 0) -> list:
    calls = []

    def run(cmd, check=False, **kwargs):
        calls.append(cmd)
        if check and returncode:
            raise subprocess.CalledProcessError(returncode, cmd)
        return subprocess.CompletedProcess(cmd, returncode, stdout=stdout)

    monkeypatch.setattr(pm.subprocess, "run", run)
    return calls


def test_plan_command_writes_the_list_and_prints_the_matrix(monkeypatch, tmp_path, capsys):
    mutants = planned("m0", "m1")["mutants"]
    calls = fake_cargo(monkeypatch, json.dumps(mutants))
    diff, plan = tmp_path / "pr.diff", tmp_path / "plan.json"
    diff.write_text("+++ b/crates/a-fix/src/lib.rs\n")
    assert pm.main(["plan", str(diff), str(plan)]) == 0
    assert calls == [["cargo", "mutants", f"--in-diff={diff}", "--list", "--json"]]
    assert json.loads(plan.read_text()) == planned("m0", "m1")
    assert json.loads(capsys.readouterr().out) == [{"package": pm.WHAT, "shard": "0/1"}]


@pytest.mark.parametrize("rust_changed", [True, False])
def test_plan_command_with_nothing_to_mutate(monkeypatch, tmp_path, capsys, rust_changed):
    calls = fake_cargo(monkeypatch)
    diff, plan = tmp_path / "pr.diff", tmp_path / "plan.json"
    diff.write_text("+++ b/crates/a-fix/src/data.rs\n" if rust_changed else "")
    assert pm.main(["plan", str(diff), str(plan)]) == 0
    assert len(calls) == rust_changed
    assert json.loads(plan.read_text()) == planned(rust_changed=rust_changed)
    assert capsys.readouterr().out == "[]\n"


def test_plan_command_fails_when_the_list_fails(monkeypatch, tmp_path):
    fake_cargo(monkeypatch, returncode=1)
    diff, plan = tmp_path / "pr.diff", tmp_path / "plan.json"
    diff.write_text("+++ b/crates/a-fix/src/lib.rs\n")
    with pytest.raises(subprocess.CalledProcessError):
        pm.main(["plan", str(diff), str(plan)])
    assert not plan.exists()


def fake_run(monkeypatch, tmp_path) -> tuple[Path, list]:
    """Replaces cargo in `run`: one package changed, another depends on it."""
    package = {"manifest_path": f"{tmp_path}/crates/a-fix/Cargo.toml", "dependencies": []}
    check = {
        "name": "check-a",
        "manifest_path": f"{tmp_path}/crates/check-a/Cargo.toml",
        "dependencies": [{"name": "a-fix"}],
    }
    calls: list = []
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(pm, "workspace_packages", lambda: [{"name": "a-fix"} | package, check])

    def baseline(tests):
        calls.append(("baseline", tests))
        return 3.0

    def cargo_mutants(selection, tests, limit, out):
        calls.append(("mutants", selection, tests, limit, out))
        return {"m0": wm.CAUGHT, "m1": wm.UNVIABLE}, {"m1": "E0277: no"}

    monkeypatch.setattr(wm, "baseline", baseline)
    monkeypatch.setattr(wm, "cargo_mutants", cargo_mutants)
    diff = tmp_path / "pr.diff"
    diff.write_text("+++ b/crates/a-fix/src/lib.rs\n")
    return diff, calls


def test_run_tests_the_unchanged_code_first_and_gives_every_mutant_all_tests(monkeypatch, tmp_path):
    diff, calls = fake_run(monkeypatch, tmp_path)
    out = tmp_path / "out.json"
    assert pm.main(["run", str(diff), "1/3", str(out)]) == 0
    selection = [f"--in-diff={diff}", "--shard=1/3", "--sharding=round-robin"]
    tests = ["a-fix", "check-a"]
    assert calls == [
        ("baseline", tests),
        ("mutants", selection, tests, None, tmp_path / "work"),
    ]
    result = json.loads(out.read_text())
    assert (result["package"], result["shard"]) == (pm.WHAT, "1/3")
    assert result["mutants"] == {"m0": wm.CAUGHT, "m1": wm.UNVIABLE}
    assert result["unviable"] == {"m1": "E0277: no"}


def test_run_has_no_result_when_the_unchanged_code_fails(monkeypatch, tmp_path):
    diff, calls = fake_run(monkeypatch, tmp_path)

    def failing(tests):
        raise subprocess.CalledProcessError(101, "cargo test")

    monkeypatch.setattr(wm, "baseline", failing)
    out = tmp_path / "out.json"
    with pytest.raises(subprocess.CalledProcessError):
        pm.main(["run", str(diff), "0/1", str(out)])
    assert not calls
    assert not out.exists()


def test_without_a_limit_cargo_mutants_sets_its_own(monkeypatch, tmp_path):
    """The rule for the time limit is the single job's; the weekly run gives a limit."""
    calls = []

    def run(cmd, **kwargs):
        calls.append(cmd)
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(wm.subprocess, "run", run)
    (tmp_path / "mutants.out").mkdir()
    (tmp_path / "mutants.out/outcomes.json").write_text('{"outcomes": []}')
    for limit in (None, 30):
        wm.cargo_mutants(["--shard=0/2"], ["a", "b"], limit, tmp_path)
    own, given = calls
    assert not [arg for arg in own if arg.startswith(("--baseline", "--timeout"))]
    assert set(given) - set(own) == {"--baseline=skip", "--timeout=30"}
    assert "--test-package=a,b" in own


NAMES = [f"m{i}" for i in range(21)]
HALVES = [
    shard("0/2", dict.fromkeys(NAMES[0::2], wm.CAUGHT)),
    shard("1/2", dict.fromkeys(NAMES[1::2], wm.CAUGHT)),
]


def test_all_caught_passes():
    text, status = pm.report(planned(*NAMES), HALVES, "success")
    assert status == 0
    assert "**Mutation score: 100.0%** (21 caught of 21 testable mutants)" in text
    assert f"| {pm.WHAT} | 1/2 | 10 | 2 (10) |" in text


@pytest.mark.parametrize("outcome", [wm.MISSED, wm.TIMEOUT])
def test_one_survivor_fails(outcome):
    bad = shard("1/2", HALVES[1]["mutants"] | {"m1": outcome})
    text, status = pm.report(planned(*NAMES), [HALVES[0], bad], "success")
    assert status == 1
    assert "1 surviving mutant(s); at most 0 allowed" in text
    assert "- `m1`" in text


CUT_OFF = shard("1/2", dict.fromkeys(NAMES[1:19:2], wm.CAUGHT))


@pytest.mark.parametrize(
    ("shards", "result", "reason"),
    [
        (HALVES[:1], "success", f"no result from shard 1/2 of `{pm.WHAT}`"),
        (HALVES[:1], "success", "10 of 21 mutants were not tried"),
        ([HALVES[0], CUT_OFF], "success", "1 of 21 mutants were not tried"),
        ([*HALVES, HALVES[1]], "success", "10 results are for mutants tried twice"),
        (
            [HALVES[0], shard("1/2", HALVES[1]["mutants"] | {"other": wm.CAUGHT})],
            "success",
            "1 results are for mutants tried twice or not in the list",
        ),
        (
            [HALVES[0], shard("1/2", HALVES[1]["mutants"] | {"m1": "Failure"})],
            "success",
            "`m1` ended as Failure",
        ),
        ([], "skipped", "21 of 21 mutants were not tried"),
        (HALVES, "failure", "the shard jobs ended as `failure`"),
        (HALVES, "cancelled", "the shard jobs ended as `cancelled`"),
        (HALVES, "skipped", "the shard jobs ended as `skipped`"),
    ],
)
def test_an_incomplete_run_fails(shards, result, reason):
    text, status = pm.report(planned(*NAMES), shards, result)
    assert status == 1
    assert "the run is incomplete, so it has no score" in text
    assert reason in text
    assert "Mutation score:" not in text


@pytest.mark.parametrize(
    ("rust_changed", "why"), [(True, "no mutable functions"), (False, "No Rust code changed")]
)
def test_nothing_to_mutate_passes(rust_changed, why):
    text, status = pm.report(planned(rust_changed=rust_changed), [], "skipped")
    assert status == 0
    assert why in text


@pytest.mark.parametrize(
    ("shards", "result"), [([], "success"), ([], "failure"), (HALVES, "skipped")]
)
def test_an_empty_plan_with_anything_but_skipped_shards_fails(shards, result):
    text, status = pm.report(planned(), shards, result)
    assert status == 1
    assert "the list of mutants is empty" in text


def test_merge_command_reads_every_shard(tmp_path, capsys):
    plan, results = tmp_path / "plan.json", tmp_path / "shards"
    plan.write_text(json.dumps(planned(*NAMES)))
    for i, s in enumerate(HALVES):
        (results / f"mutants-shard-{i}").mkdir(parents=True)
        (results / f"mutants-shard-{i}/shard-{i}.json").write_text(json.dumps(s))
    merge = ["merge", str(plan), str(results), "--shards-result", "success"]
    assert pm.main(merge) == 0
    assert "100.0%" in capsys.readouterr().out
    (results / "mutants-shard-1/shard-1.json").unlink()
    assert pm.main(merge) == 1
    assert "no score" in capsys.readouterr().out


def jobs(workflow: str) -> dict[str, str]:
    """The text of each job of a workflow file, by its id."""
    text = (ROOT / ".github/workflows" / workflow).read_text().split("\njobs:\n")[1]
    parts = re.split(r"^  ([\w-]+):$", text, flags=re.MULTILINE)
    return dict(zip(parts[1::2], parts[2::2], strict=True))


def test_the_required_check_always_runs_and_judges_both_steps():
    """GitHub counts a skipped required check as passed; `main` requires `mutants`."""
    job = jobs("ci.yml")["mutants"]
    assert "\n    name:" not in job
    assert "\n    needs: [mutants-plan, mutants-shard]\n" in job
    assert "\n    if: always() && github.event_name == 'pull_request'\n" in job
    assert "if: needs.mutants-plan.result != 'success'\n" in job
    assert '--shards-result "${{ needs.mutants-shard.result }}"' in job


def test_the_shards_leave_runners_for_other_jobs():
    assert f"\n      max-parallel: {pm.MAX_SHARDS} " in jobs("ci.yml")["mutants-shard"]
