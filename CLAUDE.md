# rust-sci-verify: rules for Claude

Start every session by reading `docs/status.md`. Read `docs/roadmap.md` only when planning.

## Rules
1. Small PRs, one function family each: code, reference tests, docs together. The PR
   description explains in plain language what changed, why, how it was verified, and
   shows coverage and the mutation score.
2. Every PR has a **Checks changed** section listing any change to tolerances,
   thresholds, expected failures, conventions, tags or workflow files, with the reason.
   Write "none" if there are none. No cheap greens: never loosen a check to pass.
3. Every expected failure cites an existing `findings/NNN-crate-function.md` (CI checks).
   Claude approves findings after the checklist in `findings/README.md` (owner, 2026-10-14).
4. Tags (pole, overflow, ...) are assigned by rules in `reference/`, never by hand.
   A finite crate value at a pole or overflow point is "crate wrong".
5. mpmath is the arbiter. A SciPy/crate disagreement is not a bug until mpmath says so.
6. Nothing speculative: code exists only if wired in, documented and reference-tested.
7. Every algorithm cites its source and license; every function documents its verified
   accuracy. Port only from clearly licensed sources (Boost, papers); not Cephes.
8. Never contact other projects (issues, PRs, comments) without the owner's explicit
   approval per item. Never publish to crates.io without approval.
9. The weekly job only reports (issue in this repo); it never changes committed data.
10. Push at the end of each meaningful step. One milestone per session; then update
    `docs/status.md`, push, and tell the owner to start a fresh session.
11. Merging (owner, 2026-12-01): a Claude session merges its own PR with a merge commit
    (no squash or rebase) once every required check passes and the branch is up to date
    with `main`. The owner can say stop at any time. Never commit to `main` directly.
12. Standing approval (owner, 2026-10-16; merging added 2026-12-01): pushing branches to
    `origin`, opening or updating PRs in this repo, and merging them under rule 11 need
    no extra ask. Rule 8 still applies to other projects.

## Commands (keep output quiet)
```sh
cargo fmt --all --check
cargo clippy -q --all-targets --locked -- -D warnings
cargo test -q --locked                         # also rewrites reports/*.md
cd reference && uv sync -q --locked && uv run -q python -m rsv_reference   # regenerate data
cd reference && uv run -q pytest -q && uv run -q ruff check . ../scripts && uv run -q ruff format --check . ../scripts
cd reference && uv run -q pytest -q ../scripts/tests          # guardrail script tests
python3 scripts/check_orphans.py && python3 scripts/check_api_tests.py && python3 scripts/check_pins.py && cargo machete
python3 scripts/check_fixes.py --run-tests                # fix crates equal their patches
cargo test -q --locked --manifest-path crates/check-splinify/Cargo.toml   # needs gfortran; outside the workspace
```
Guardrails are explained in `docs/guardrails.md`.
Never print whole data files or CI logs; query data with scripts, tail/grep logs.
Mutation testing runs in CI; locally only on the single function being fixed.

## Layout
- `crates/harness`: shared library (data loading, classification, reports).
- `crates/check-<crate>`: one crate per verified target crate (pins its version). `check-splinify` is a
  workspace of its own, because it needs gfortran (`docs/guardrails.md`).
- `crates/<crate>-fix`: a fix for a target crate, verbatim copy of `fixes/<crate>/*.patch`.
- `reference/`: pinned Python generator; data in `reference/data/<function>.jsonl`.
- `scripts/`: guardrails and weekly-job helpers (tested in `scripts/tests/`).
- `reports/`, `findings/`, `fixes/` (upstream-ready patches), `docs/` (status, roadmap,
  conventions, data-format, guardrails).
