# Guardrails

Every guardrail runs in CI (`.github/workflows/ci.yml`); a violation fails the
pull request. Each one is listed with how it works and why.

| # | Guardrail | CI job | How |
|---|---|---|---|
| 1 | No orphan `.rs` files | `guardrails` | `scripts/check_orphans.py` builds everything (`cargo build` and `cargo test --no-run`, all targets) and reads the compiler's own dep-info files for the artifacts of *that* run. Any `.rs` under `crates/` not listed is an orphan. The crate outside the workspace is left to its own job, which runs the script on it. |
| 2 | Warnings are errors | `clippy`, all jobs | `cargo clippy --all-targets -- -D warnings`, `RUSTFLAGS=-D warnings`, and workspace lints deny `dead_code`, `unused`, `unreachable_pub`, `missing_docs`, `unsafe_code`. |
| 3 | No stubs | `clippy` | Workspace lints deny `clippy::todo`, `clippy::unimplemented`, `clippy::dbg_macro`. One exception: the verbatim copy of sci-rs's `iirfilter_dyn` in `sci-rs-fix` keeps the release's own `todo!()` for the filter types it does not have. |
| 4 | Coverage at least 90% of lines | `coverage` | `cargo llvm-cov --workspace --fail-under-lines 90`; the table goes to the job summary. |
| 5 | Mutation testing | `mutants` (PRs), weekly `mutants-full` | `cargo-mutants` on the PR's changed Rust code; all code weekly. Score in the job summary (`scripts/mutation_score.py`). Both runs are split over several jobs (`scripts/pr_mutants.py`, `scripts/weekly_mutants.py`). Rule below. |
| 6 | Every public function has a reference test | `guardrails` | `scripts/check_api_tests.py`; see below. |
| 7 | No unused dependencies | `guardrails` | `cargo machete`. |
| 8 | Pinned versions | `guardrails` | `scripts/check_pins.py`: exact toolchain in `rust-toolchain.toml`; `Cargo.lock` and `reference/uv.lock` committed; Python deps `==`; target crates `=x.y.z`; CI tools `@version`. It also fails if a crate outside the workspace has other lints than the workspace, or lacks its jobs (below). |
| 9 | A tested fix is the patch offered upstream | `guardrails` | `scripts/check_fixes.py --run-tests`: applies the `fixes/` patches of each fix crate, in order, to the pinned upstream source, checks that the items listed under `[package.metadata.rsv.fix]` in the fix crate (top-level `fn`, `const`, `static`, `struct` and `enum` items, impl methods named `impl <header> fn <method>`, where the header may go on with a where clause, and trait methods named `trait <Trait> fn <method>`; attributes and doc comments are not compared) equal the patched ones character for character, each looked up in the fix crate's file of the same path if there is one, and runs the patched crate's own tests, for a release without a `Cargo.lock` with the one named by `lock`, with the features in `test_features`, without the dev-dependencies in `drop_dev_dependencies` (welch-sde: a chart crate that its unit tests do not use), and only the targets in `test_targets` if it is given (scirs2-signal and the crates of part 115: the unit tests). They run with the Rust version of `rust-toolchain.toml`. CI makes compiler warnings errors here too, unless the fix crate says with `upstream_warnings` which warnings the published source has of its own; then they are only reported, and every test still runs. The tests get fixed seeds for their random numbers, because some judge a mean of unseeded draws and a sound crate fails those now and then (below). See `fixes/README.md`. |
| 10 | Committed data equals a fresh regeneration | `reference-fresh`, weekly `reference-fresh` | `python -m rsv_reference` regenerates the data, then `git status` must show no change in `reference/data/` (untracked files included). Pushes to `main` and the weekly run regenerate every dataset; pull requests only the datasets `scripts/select_datasets.py` says they can have changed. See below. |

The guardrail scripts have their own tests (`scripts/tests/`), run in the
`guardrails` job.

## The crate outside the workspace

splinify compiles Fortran, so `crates/check-splinify` is a workspace of its own, with its own `Cargo.lock`: nobody
who builds the normal workspace should need gfortran (owner, question 13 in `docs/status.md`). The root `Cargo.toml`
lists it under `exclude`, and `scripts/outside.py` reads that list. Nothing is waived for it:

| Guardrail | Where it runs for `check-splinify` |
|---|---|
| format, clippy, tests, "reports match", coverage, orphans | the CI job `splinify`, the only one that installs gfortran (Ubuntu's package; another release than 13 stops the job, because the compiler can change last digits) |
| public functions, pins (its `Cargo.lock` included), unused dependencies | the `guardrails` job, with all other crates: these only read files |
| lints and Rust version | copied into its manifest, which cannot inherit them; `check_pins.py` compares them with the root's |
| reference data | the datasets are those of the other crates, so `reference-fresh` covers them |
| mutation testing | **left out on purpose:** like every check crate it has only test code, which cargo-mutants does not mutate. What it uses of `harness` is mutated and tested in the workspace |
| weekly run on the newest releases | the job `splinify` in `weekly.yml`, on the committed data; it reports in an issue of its own, labelled `weekly-splinify` |

The CI job takes about 1 minute, 13 seconds of it to install gfortran (measured 2026-12-26, nothing cached). A crate cannot be put on the `exclude` list and forgotten: `check_pins.py` fails if the CI or the weekly job for it is
missing, or a step in it. By hand:

```sh
sudo apt-get install gfortran
cargo test --manifest-path crates/check-splinify/Cargo.toml   # also rewrites reports/splinify-0.2.2.md
```

## Random numbers in the upstream tests

Some upstream suites draw random numbers without a seed. `test_pareto_rvs` of
scirs2-stats asks that the mean of 1,000 draws is within 0.2 of 1.5, which a right
generator misses about once in 7,400 runs (108 of 800,000 simulated ones); it did on
`main` on 2026-12-25 and failed the `guardrails` job. `scripts/check_fixes.py`
therefore puts a small library in front of the C library's `getrandom` in the test
programs, so that each test draws the same numbers in every run. Every test still runs,
with its own limits; what is lost is that each run tried other numbers. The seeds
are the first ones tried (the bytes 1, 1, 1, ...), and all suites pass with them. If an
upstream test ever fails with them, it fails every time, so look at the test and
don't look for other seeds. Generators that ask the kernel directly (the crate `getrandom` 0.2, so
`rand` 0.8) are not reached; no upstream test that uses them has failed by chance.

## Mutation-testing rule (approved by the owner)

A *mutant* is a small deliberate bug inserted into our code; a good test suite
fails on it ("caught"). Mutants that do not compile ("unviable") are ignored.

Our lints must not be the reason that one does not compile: a mutant that
replaces a whole function body leaves the arguments unused, which is an error
in our code (guardrail 2). So `.cargo/mutants.toml` sets `cap_lints = true`,
which turns lints into warnings in the builds of mutants, in both runs below
and nowhere else. The weekly summary lists why the remaining ones do not
compile; a lint in that list would mean that the setting is gone. What is left
are mutants with a real type error, such as a default value for a type that has none.

- **Pull requests:** the `mutants` job fails if any mutant in the changed code
  survives (missed or timed out), or has no result. How it is split: below. The only way around it is to exclude that
  mutant in `.cargo/mutants.toml` with a `# reason:` comment, typically because
  the mutant does not change behaviour so no test could catch it. The
  `guardrails` job checks that every exclusion has a reason, and every change
  to the file is a "Checks changed" item. The `mutants` job also fails if an
  exclusion matches no mutant any more: many name a line, and when a pull
  request moves that line the exclusion stops fitting, while the mutant is
  not tried again until the weekly run (part 148 found four exclusions with
  eight such mutants). An exclusion with several lines passes while one still
  fits; the weekly run shows the others.
- **Weekly full run:** fails if the score over all code is below 95%, or if any
  mutant has no result. How it is split: below.
- **Which tests run:** every test that links the mutated code, because
  implementation crates such as `puruspe-fix` are tested by the reference
  checks in the check crates: the tests of the mutated package and of every
  package that depends on it (`scripts/mutant_test_packages.py`). No other
  test can catch the mutant. The pull-request job leaves out `check-statrs`,
  whose single test (about 7 minutes) cannot finish within the 20 s each
  mutant gets there; the statrs fix is checked in its own crate,
  `check-statrs-fix`, for this reason. The weekly run includes it. Both leave
  out three checks of the released scirs2-stats that wait for calls that never
  return (`verify.rs` in `check-scirs2-stats`): no mutant of our code changes
  the release, and the endless calls slow every other test down. All other
  jobs run them. Both build
  everything at opt-level 1, so the fix checks take about 3 s instead of 15 s,
  and the checks of a mutant in `integrands` 4 s instead of 30 s. The results
  are the same.
- **Hangs:** the rule counts a mutant that times out as a survivor, so a
  check crate whose code under test has loops can guard its tests with a
  watchdog (`crates/check-statrs-fix/src/watchdog.rs`): a call that runs
  over 5 s ends the test process with an error, and so does a whole test
  that runs over `RSV_TEST_TIME_LIMIT_SECS`, which the mutation jobs
  set to 12 (ordinary runs set no total limit). `check-scirs2-stats`,
  `check-anofox-statistics`, `check-cdflib`, `check-puruspe` and `check-special`, the last four with their fix crates, have only the
  total limit (`src/clock.rs`). An endless or very slow mutant
  then fails instead of timing out.

### Pull requests: how the check is split

One machine tried the mutants one after another, up to 5 hours for a large pull
request (part 130). Three steps do it now (`scripts/pr_mutants.py`, which explains
them; jobs in `ci.yml`):

1. `mutants-plan` checks the exclusions, lists the mutants of the changed code
   and splits the list into one shard for every 20 mutants, 12 at most.
2. `mutants-shard` tries every n-th mutant of the list, with the cargo-mutants
   command that the single job ran: the same tests and the same time limit for
   every mutant. First it runs all of those tests on the unchanged code, which the
   single job did not do, and stops if they fail: a broken or too slow test would
   make every mutant look caught.
3. `mutants` gives the verdict, and is the check that the rules of `main` require.
   It fails if a mutant survived, and also if planning failed, if a shard failed,
   was cut off or cancelled, or if any mutant of the list has no result or two.
   It always runs, because GitHub counts a skipped required check as passed.

Measured on 2026-12-28 (part 153), from the first job to the verdict: 39 minutes
instead of 5 hours 15 minutes for 1,234 mutants (part 130), and 13 instead of 70
for 850 (part 129), with the same verdicts. A shard needs 3 to 5 minutes for the
builds before its first mutant, so a small change gains little. The runner time in
all is about a quarter more, which costs nothing, because the repository is public.

A mutant whose tests take nearly the 20 s of the time limit can be caught on a fast
machine and time out on a slow one, as in the single job. The remedy is a time limit
in the test itself ("Hangs", above), not another run.

At most 12 shards run at a time, because GitHub runs 20 jobs at a time and a pull
request has seven other checks. The weekly run takes up to 15 of the 20 while it
lasts, so a pull request on a Monday waits longer.

### Weekly full run

One job cannot try every mutant within its limit any more, so `weekly.yml`
splits the run (`scripts/weekly_mutants.py`, which explains each step):

1. `mutants-plan` lists every mutant of the workspace and splits the list into
   shards of one package each. The number of shards follows from the number of
   mutants, so new code gets new jobs, not longer ones.
2. `mutants-shard` tries one shard. It first runs the same tests on the
   unchanged code and stops if they fail, because then every mutant would look
   caught (cargo-mutants itself runs only the mutated package's own tests
   there). A mutant's tests run in up to three passes, and only the mutants
   that no test has failed on go to the next one: for `harness` and
   `integrands` their own tests first, then all their dependents, and
   `check-statrs` last, with three times the time that it takes on the
   unchanged code.
3. `mutants-full` puts the results together into one score. If a shard failed
   or was cut off, or any mutant of the list has no result or two, it fails
   and says that the run is incomplete and has no score.

Measured on 2026-12-28: 19,989 mutants in 54 shards of up to 400, 4 hours 20
minutes from start to end. Five shards of scirs2-stats-fix, whose mutants take up
to 20 s each, were cut off at the 120 minutes that a shard may take, so that run
has no score. Since part 153 a shard has at most 200 mutants. (On 2026-12-25 it
was 7,960 mutants in 25 shards and 72 minutes.) The repository is public, so
GitHub bills none of it.

To run it by hand, on any branch: Actions tab, "Weekly verification", "Run
workflow", with "Only the mutation run on all code" ticked.

### Why not a percentage for pull requests

A fixed percentage is not used for pull requests because they are small: one
survivor out of five mutants would already be 80%.

## Coverage: what is counted, and exclusions

`cargo llvm-cov` counts every line compiled in the workspace, test modules
included. **There are no exclusions.** If one is ever needed (for example a
line that is reachable only when the disk is full), it must use
`#[coverage(off)]` or be listed here with the reason, and it appears in the PR's
"Checks changed" section.

## "Every public function has a reference test"

Each crate declares a role in `Cargo.toml` under `[package.metadata.rsv]`:

- **implementation**: scientific code we write (Phases B and C). Every `pub fn`
  must be named by a check (`function: "crate::path::name"`) in a check crate,
  i.e. verified against mpmath/SciPy reference data.
- **check**: verifies one target crate; it defines no `pub fn`.
- **harness**: test tooling; it contains no scientific functions. Its own
  correctness is guarded by coverage and mutation testing instead.

There are no implementation crates yet, so today this guardrail enforces the
roles and the "check crates export nothing" rule; it starts biting in Phase C.

## Which datasets a pull request regenerates

Regenerating everything takes over ten minutes and grows with every dataset,
so on a pull request `scripts/select_datasets.py` decides, and prints one line
per dataset saying whether it is regenerated and why (also in the job summary).
It is safe because `python -m rsv_reference` generates each dataset in its own
fresh process, so a dataset's file depends only on:

1. the Python environment and the generator: any change under `reference/`
   other than `functions.py`, `data/` and `tests/`, or to `ci.yml` or the
   script itself, regenerates **everything**;
2. the parts of `functions.py` that run in every process at import (imports,
   module-level statements, decorated functions, assignments that call
   anything but `Spec`, and everything those reach): any change regenerates
   **everything**;
3. the definitions its `Spec` reaches through names, transitively: if any of
   them changed (compared as syntax trees, so comments and formatting do not
   count), or its data file changed, or it is new, **that dataset** is
   regenerated.

Anything the analysis cannot follow (`globals()`, `eval`, a name bound twice,
an import outside a short list, a module that `functions.py` imports importing
it back) regenerates everything. The script fails the job if the datasets it
reads from the source differ from the imported registry, or if a data file has
no dataset (or a dataset no file), so nothing is skipped silently. Every
commit on `main` finishes a full regeneration (CI runs on `main` are not
cancelled), and the weekly workflow repeats it with the pinned versions and
opens a `reference-stale` issue if anything differs.

## Weekly job (`.github/workflows/weekly.yml`)

Mondays 06:23 UTC, or by hand from the Actions tab ("Run workflow").

1. `scripts/relax_pins.py` lets Cargo take the newest release of every checked
   crate. It loosens the version requirement however it is written, in the check
   crates and in the fix crates that use the same crate: Cargo allows only one
   0.4.x of a crate in the workspace, so a fix crate's `=0.4.1` would hold the
   check back too. The other dependencies of those crates (ndarray, nalgebra, ...)
   are set to the version the checked crate itself uses, so that their types match.
   Then it compares each crate with the newest release on crates.io and prints
   the table (also in the job summary).
2. Upgrades SciPy, NumPy and mpmath in a separate Python environment and
   regenerates the reference data.
3. `scripts/weekly_test.py` builds everything, leaves out the crates that do not
   build with the new releases, and runs `cargo test` on the rest.
4. `scripts/weekly_compare.py` compares with the committed data and reports. If
   anything differs, it opens an issue labelled `weekly-verification` in this
   repository, or updates the open one. It never posts anywhere else. A check
   that did not build and a newest release that Cargo did not pick (for example
   because it needs a newer Rust than `rust-toolchain.toml` names) count as
   differences; the issue lists them, the first with their compiler errors. A new release that
   changes no result opens no issue; it is in the job summary's table.
5. Runs mutation testing on all code, split over several jobs, and reports one score
   ("Weekly full run" above).

All of it happens in the runner's working copy. **Nothing is committed**: the job can
only read the repository. To try it by hand, use a throwaway clone, because the scripts
rewrite the manifests, `Cargo.lock` and `reports/`.

**No checked crate is skipped unnoticed.** On every pull request the `guardrails` job runs
`scripts/tests/test_weekly_releases.py` on the committed manifests: it fails if a
check crate has no dependency on the crate it is named after, or if a requirement on
any checked crate is still limited after loosening. `scripts/relax_pins.py` also stops
with an error when it cannot rewrite a requirement.
