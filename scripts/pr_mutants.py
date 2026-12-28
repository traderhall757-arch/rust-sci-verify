#!/usr/bin/env python3
"""The mutation check of a pull request, split over several CI jobs.

One job after another tried every mutant of the changed code, up to 5 hours for
a large pull request. The `mutants` check now takes three steps
(docs/guardrails.md, "Pull requests: how the check is split"):

  plan PR_DIFF PLAN_JSON          list the mutants of the changed code; prints
                                  the job matrix
  run PR_DIFF K/N OUT_JSON        try one shard, every N-th mutant of that list,
                                  and write what became of each
  merge PLAN_JSON DIR --shards-result RESULT
                                  the verdict: fails if a mutant survived, or if
                                  any mutant of the list has no result

Run from the repository root. PR_DIFF is `git diff BASE...HEAD -- '*.rs'`. `run`
changes the sources while it works (cargo mutants --in-place), so it is for a
throwaway checkout.

**The same check as in one job.** Every shard runs the cargo-mutants command that
the single job ran, on the same diff, with only its part of the mutants: the same
tests for every mutant (those of all changed packages and of the packages that
depend on them, scripts/mutant_test_packages.py), and the time limit that
cargo-mutants sets itself, 20 s or five times what the mutated packages' own tests
take. The weekly run (scripts/weekly_mutants.py) chooses its tests per package, in
passes, and allows 30 s or more; a mutant could be caught there that times out here.

**One thing is stricter.** cargo-mutants runs only the mutated packages' own tests
on the unchanged code. If another package's tests failed there (or needed longer
than their watchdog allows, on a slow machine), every mutant would look caught. So
each shard first runs all the tests on the unchanged code, and has no result if
they fail.
"""

import argparse
import json
import math
import subprocess
import sys
import time
from pathlib import Path

import weekly_mutants
from mutant_test_packages import changed_files, select, workspace_packages

# The shards that run at a time (max-parallel in ci.yml is the same number). GitHub
# runs 20 jobs at a time; a pull request has seven other checks.
MAX_SHARDS = 12
# Below this many mutants a shard would spend most of its time on building.
SHARD_MIN = 20
# Stands where the weekly run names the package of a shard.
WHAT = "changed code"


def plan(count: int) -> list[dict]:
    """The job matrix for this many mutants."""
    n = min(MAX_SHARDS, math.ceil(count / SHARD_MIN))
    return [{"package": WHAT, "shard": f"{k}/{n}"} for k in range(n)]


def list_mutants(diff: Path) -> list[dict]:
    """The mutants of the changed code, less the exclusions in .cargo/mutants.toml."""
    cmd = ["cargo", "mutants", f"--in-diff={diff}", "--list", "--json"]
    listed = subprocess.run(cmd, stdout=subprocess.PIPE, text=True, check=True).stdout
    # cargo-mutants prints nothing if the changed lines hold nothing to mutate.
    return json.loads(listed) if listed.strip() else []


def run(diff: Path, shard: str, out: Path) -> dict:
    """What became of the mutants of one shard."""
    tests = select(workspace_packages(), Path.cwd(), changed_files(diff.read_text()))
    print(f"Tests of {', '.join(tests)}", flush=True)
    took = weekly_mutants.baseline(tests)
    selection = [f"--in-diff={diff}", f"--shard={shard}", "--sharding=round-robin"]
    start = time.monotonic()
    tried, why = weekly_mutants.cargo_mutants(selection, tests, None, out.parent / "work")
    timing = {
        "tests": tests,
        "baseline_secs": round(took, 1),
        "mutants": len(tried),
        "secs": round(time.monotonic() - start),
    }
    return {
        "package": WHAT,
        "shard": shard,
        "passes": [timing],
        "mutants": tried,
        "unviable": why,
    }


def report(planned: dict, shards: list[dict], shards_result: str) -> tuple[str, int]:
    """The markdown for the job summary and the exit status.

    shards_result: what GitHub says about the shard jobs together: `success`, or
    `skipped` if there was nothing to try; anything else fails the check.
    """
    mutants = planned["mutants"]
    if not mutants and not shards and shards_result == "skipped":
        why = (
            "The changed Rust code contains no mutable functions."
            if planned["rust_changed"]
            else "No Rust code changed in this pull request."
        )
        return f"## Mutation testing\n\n{why}\n", 0
    outcomes, problems = weekly_mutants.merge(mutants, plan(len(mutants)), shards)
    if shards_result != "success":
        problems.insert(0, f"the shard jobs ended as `{shards_result}`")
    return weekly_mutants.report(outcomes, problems, shards, max_survivors=0)


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description="A pull request's mutation run, split over jobs.")
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("plan")
    p.add_argument("diff", type=Path)
    p.add_argument("plan", type=Path)
    p = sub.add_parser("run")
    p.add_argument("diff", type=Path)
    p.add_argument("shard")
    p.add_argument("out", type=Path)
    p = sub.add_parser("merge")
    p.add_argument("plan", type=Path)
    p.add_argument("dir", type=Path)
    p.add_argument("--shards-result", required=True)
    args = parser.parse_args(argv)
    if args.command == "plan":
        rust_changed = bool(args.diff.read_text().strip())
        mutants = list_mutants(args.diff) if rust_changed else []
        args.plan.write_text(json.dumps({"rust_changed": rust_changed, "mutants": mutants}))
        print(json.dumps(plan(len(mutants))))
        return 0
    if args.command == "run":
        args.out.write_text(json.dumps(run(args.diff, args.shard, args.out.resolve())))
        return 0
    shards = [json.loads(f.read_text()) for f in sorted(args.dir.rglob("*.json"))]
    text, status = report(json.loads(args.plan.read_text()), shards, args.shards_result)
    print(text, end="")
    return status


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
