#!/usr/bin/env python3
"""The weekly mutation run on all code, split over several CI jobs.

One job cannot try every mutant within its time limit any more, so the weekly
workflow does it in three steps (docs/guardrails.md, "Weekly full run"):

  plan LIST_JSON            split the mutants of `cargo mutants --workspace
                            --list --json` into shards; prints the job matrix
  run PACKAGE K/N OUT_JSON  try one shard and write what became of each mutant
  merge LIST_JSON DIR       put the shards' results together: one score, or an
                            error if any mutant of the list has no result

The pull-request run (scripts/pr_mutants.py) uses the same pieces.

Run from the repository root. `run` changes the sources while it works (cargo
mutants --in-place), so it is for a throwaway checkout.

**Which tests a mutant gets.** Every test that links the mutated code: those of
its own package and of every package that depends on it. No other test can
notice the change. Together the passes below run all of them; a mutant
goes to the next pass only if no test has failed on it yet, which saves time
and cannot change whether it is caught:

1. its own package's tests, if several packages depend on it (`harness`,
   `integrands`): most mutants fail there, without linking 30 test programs;
2. the tests of all its dependents but the slow ones;
3. the slow ones (`check-statrs`).

**Baseline.** cargo-mutants runs only the mutated package's own tests on the
unchanged code. If another package's tests failed there, every mutant would
look caught. So `run` first runs each pass's tests itself, stops if they fail,
and allows a mutant a multiple of the time they took.
"""

import argparse
import json
import math
import os
import re
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import mutation_score
from mutant_test_packages import SLOW, dependents, workspace_packages

# At opt-level 1 the slowest fix checks take 3 s instead of 15 s, with the
# same results (Rust's floating-point semantics do not depend on it).
CARGO_CONFIG = "--config=profile.dev.opt-level=1"
# A test with a watchdog (check-statrs-fix) that runs longer than this fails,
# so that an endless mutant is caught instead of timing out.
WATCHDOG_SECS = 12
# The compiler flags that cargo-mutants uses for `cap_lints = true`
# (.cargo/mutants.toml), so that the baseline shares the build of the dependencies.
RUSTFLAGS = "--cap-lints=warn"

# Mutants per shard. One takes 3 to 8 s on GitHub's runners, so a full shard
# needs 20 to 50 of the 120 minutes that the workflow allows it. The slowest are
# those of sci-rs-fix, 13 to 17 s: its 219 take 48 to 63 minutes, but 400 of them
# would take up to 115, so make this smaller if that crate grows past 300. More
# shards of fewer mutants would only wait for a free runner: GitHub runs 20 jobs
# at a time.
SHARD_SIZE = 400

CAUGHT, MISSED, TIMEOUT, UNVIABLE = "CaughtMutant", "MissedMutant", "Timeout", "Unviable"
SUMMARIES = {CAUGHT, MISSED, TIMEOUT, UNVIABLE}


def plan(mutants: list[dict]) -> list[dict]:
    """The job matrix: one entry per shard, the packages in the list's order."""
    shards = []
    for package, count in Counter(m["package"] for m in mutants).items():
        n = math.ceil(count / SHARD_SIZE)
        shards += [{"package": package, "shard": f"{k}/{n}"} for k in range(n)]
    return shards


def passes(packages: list[dict], package: str) -> list[list[str]]:
    """The test packages of each pass for a mutant in `package`."""
    users = dependents(packages, {package})
    quick, slow = sorted(users - SLOW), sorted(users & SLOW)
    first = [[package], quick] if len(quick) > 1 else [sorted([package, *quick])]
    return [*first, slow] if slow else first


def time_limit(baseline_secs: float) -> int:
    """How long a mutant's tests may take, from the time the unchanged code takes."""
    return max(30, math.ceil(3 * baseline_secs))


def summaries(outcomes: dict) -> dict[str, str]:
    """Mutant name to outcome, from cargo-mutants' outcomes.json."""
    found = {}
    for o in outcomes["outcomes"]:
        if isinstance(o["scenario"], dict):
            name = o["scenario"]["Mutant"]["name"]
            if name in found:
                raise ValueError(f"two mutants are named {name}")
            found[name] = o["summary"]
    return found


def combine(before: dict[str, str], after: dict[str, str]) -> dict[str, str]:
    """The results after a further pass, which tries exactly the survivors."""
    survivors = {name for name, s in before.items() if s in {MISSED, TIMEOUT}}
    if set(after) != survivors:
        raise ValueError(f"a pass tried {len(after)} mutants, not the {len(survivors)} survivors")
    # A mutant that hung one pass's tests and is missed by the next one still
    # hung a test: it stays a timeout.
    return before | {
        name: TIMEOUT if s == MISSED and before[name] == TIMEOUT else s for name, s in after.items()
    }


def why_unviable(log: str) -> str:
    """The compiler's first error in a mutant's log: code and message, without the names in it."""
    plain = re.sub(r"\x1b\[[0-9;]*m", "", log)
    error = re.search(r"^error(?:\[(E\d+)\])?: (.*)$", plain, re.MULTILINE)
    if not error:
        return "no compiler error in the log"
    message = re.sub(r"`[^`]*`", "`_`", error[2])
    return f"{error[1]}: {message}" if error[1] else message


def reasons(outcomes: dict, out: Path) -> dict[str, str]:
    """For each mutant that did not compile, why."""
    return {
        o["scenario"]["Mutant"]["name"]: why_unviable((out / o["log_path"]).read_text())
        for o in outcomes["outcomes"]
        if isinstance(o["scenario"], dict) and o["summary"] == UNVIABLE
    }


def cargo_mutants(
    selection: list[str], tests: list[str], limit: int | None, out: Path
) -> tuple[dict[str, str], dict[str, str]]:
    """What became of each mutant, and why the ones that did not compile didn't.

    Without a limit, cargo-mutants runs its own baseline and sets the limit from it.
    """
    env = os.environ | {"RSV_TEST_TIME_LIMIT_SECS": str(WATCHDOG_SECS)}
    cmd = ["cargo", "mutants", "--in-place", "--no-shuffle", f"--test-package={','.join(tests)}"]
    if limit is not None:
        cmd += ["--baseline=skip", f"--timeout={limit}"]
    cmd += [f"--cargo-arg={CARGO_CONFIG}", f"--output={out}", *selection]
    status = subprocess.run(cmd, env=env, check=False).returncode
    # 0 = all caught, 2 = some missed, 3 = some timed out; anything else is an error.
    if status not in {0, 2, 3}:
        raise RuntimeError(f"cargo mutants ended with status {status}")
    outcomes = json.loads((out / "mutants.out/outcomes.json").read_text())
    return summaries(outcomes), reasons(outcomes, out / "mutants.out")


def baseline(tests: list[str]) -> float:
    """Runs the tests on the unchanged code; returns the seconds they took."""
    env = os.environ | {"RSV_TEST_TIME_LIMIT_SECS": str(WATCHDOG_SECS), "RUSTFLAGS": RUSTFLAGS}
    cmd = ["cargo", "test", "-q", "--locked", CARGO_CONFIG, *[f"--package={t}" for t in tests]]
    subprocess.run([*cmd, "--no-run"], env=env, check=True)
    start = time.monotonic()
    subprocess.run(cmd, env=env, check=True)
    return time.monotonic() - start


def run(package: str, shard: str, out: Path) -> dict:
    results: dict[str, str] = {}
    unviable: dict[str, str] = {}
    selection = [f"--package={package}", f"--shard={shard}", "--sharding=round-robin"]
    timings = []
    for i, tests in enumerate(passes(workspace_packages(), package)):
        if i:
            left = [name for name, s in results.items() if s in {MISSED, TIMEOUT}]
            if not left:
                break
            selection = [f"--package={package}", *[f"--re=^{re.escape(n)}$" for n in left]]
        print(f"Pass {i + 1}: tests of {', '.join(tests)}", flush=True)
        took = baseline(tests)
        start = time.monotonic()
        tried, why = cargo_mutants(selection, tests, time_limit(took), out.parent / f"pass-{i + 1}")
        unviable |= why
        results = combine(results, tried) if i else tried
        timings.append(
            {
                "tests": tests,
                "baseline_secs": round(took, 1),
                "mutants": len(tried),
                "secs": round(time.monotonic() - start),
            }
        )
    return {
        "package": package,
        "shard": shard,
        "passes": timings,
        "mutants": results,
        "unviable": unviable,
    }


def merge(
    mutants: list[dict], planned_shards: list[dict], shards: list[dict]
) -> tuple[dict, list[str]]:
    """The outcomes of all shards in cargo-mutants' form, and why they are incomplete.

    planned_shards: the job matrix, as `plan` gives it.
    """
    planned = Counter(m["name"] for m in mutants)
    tried: Counter[str] = Counter()
    outcomes = []
    problems = []
    for s in shards:
        tried.update(s["mutants"].keys())
        for name, summary in s["mutants"].items():
            if summary not in SUMMARIES:
                problems.append(f"`{name}` ended as {summary}")
            outcomes.append({"scenario": {"Mutant": {"name": name}}, "summary": summary})
    done = {(s["package"], s["shard"]) for s in shards}
    for p in planned_shards:
        if (p["package"], p["shard"]) not in done:
            problems.append(f"no result from shard {p['shard']} of `{p['package']}`")
    if not planned:
        problems.append("the list of mutants is empty")
    if lacking := (planned - tried).total():
        problems.append(f"{lacking} of {planned.total()} mutants were not tried")
    if extra := (tried - planned).total():
        problems.append(f"{extra} results are for mutants tried twice or not in the list")
    count = Counter(o["summary"] for o in outcomes)
    return {
        "caught": count[CAUGHT],
        "missed": count[MISSED],
        "timeout": count[TIMEOUT],
        "unviable": count[UNVIABLE],
        "outcomes": outcomes,
    }, problems


def timing_table(shards: list[dict]) -> str:
    lines = ["", "| Package | Shard | Mutants | Minutes per pass |", "|---|---|---|---|"]
    for s in shards:
        minutes = ", ".join(f"{p['secs'] / 60:.0f} ({p['mutants']})" for p in s["passes"])
        lines.append(f"| {s['package']} | {s['shard']} | {len(s['mutants'])} | {minutes} |")
    return "\n".join(lines) + "\n"


def unviable_table(shards: list[dict]) -> str:
    """Why mutants did not compile: a lint among the reasons means that `cap_lints` is off."""
    why = [(reason, name) for s in shards for name, reason in s["unviable"].items()]
    lines = ["", "| Did not compile because | Mutants | For example |", "|---|---|---|"]
    for reason, count in Counter(reason for reason, _ in why).most_common():
        example = min(name for r, name in why if r == reason)
        lines.append(f"| {reason.replace('|', chr(92) + '|')} | {count} | `{example}` |")
    return "\n".join(lines) + "\n"


def report(
    outcomes: dict,
    problems: list[str],
    shards: list[dict],
    max_survivors: int | None = None,
    min_score: float | None = None,
) -> tuple[str, int]:
    """The markdown for the job summary and the exit status, from what `merge` gives."""
    if problems:
        lines = [
            "## Mutation testing",
            "",
            "**FAIL: the run is incomplete, so it has no score.**",
            "",
        ]
        return "\n".join([*lines, *[f"- {p}" for p in problems]]) + "\n", 1
    text = mutation_score.summary(outcomes)
    low = mutation_score.violations(outcomes, max_survivors, min_score)
    text += "".join(f"\n**FAIL:** {p}\n" for p in low)
    return text + timing_table(shards) + unviable_table(shards), 1 if low else 0


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description="The weekly mutation run, split over jobs.")
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("plan")
    p.add_argument("list", type=Path)
    p = sub.add_parser("run")
    p.add_argument("package")
    p.add_argument("shard")
    p.add_argument("out", type=Path)
    p = sub.add_parser("merge")
    p.add_argument("list", type=Path)
    p.add_argument("dir", type=Path)
    p.add_argument("--min-score", type=float, required=True)
    args = parser.parse_args(argv)
    if args.command == "plan":
        print(json.dumps(plan(json.loads(args.list.read_text()))))
        return 0
    if args.command == "run":
        args.out.write_text(json.dumps(run(args.package, args.shard, args.out.resolve())))
        return 0
    shards = [json.loads(f.read_text()) for f in sorted(args.dir.rglob("*.json"))]
    mutants = json.loads(args.list.read_text())
    outcomes, problems = merge(mutants, plan(mutants), shards)
    text, status = report(outcomes, problems, shards, min_score=args.min_score)
    print(text, end="")
    return status


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
