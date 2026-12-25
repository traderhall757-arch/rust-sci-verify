# Proposal: how to judge solvers and random draws

Status: **proposal, waiting for the owner's decision** (Milestone 12, part 116, 2026-12-25). **Nothing here is
in force.** Merging this file adopts none of its rules: no convention, dataset, tolerance, verdict or gap score
changes until the owner has answered, and then only in the part that uses the rule (parts 136 to 140 in
`docs/roadmap.md`), as a "Checks changed" item. Nothing goes to any other project (rule 8 in `CLAUDE.md`).

## The seven decisions

The numbers are those of the questions in `docs/status.md`. "Go with your picks" takes every bold option.

| No. | What it decides | Options | Suggestion | What the suggestion costs |
|---|---|---|---|---|
| 18 | **Differential equations:** how far off may the end value be? | (a) a fixed multiple of the accuracy asked for; **(b) 100 times that accuracy, carried forward by the equation itself**; (c) the error must shrink when more accuracy is asked for; (d) as (b), but 1,000 times | **(b)** | A second calculation per problem. One sound method (BDF) counts as wrong on a long swing that never fades. |
| 19 | **Minimizers:** how far off may the lowest point be? | (a) one fixed distance; (b) judge the height only; (c) judge the slope only; **(d) 10 times the distance that the accuracy asked for allows** | **(d)** | The distance is worked out per problem. Problems where it says nothing are left out. |
| 20 | **Root finders and curve fits** | (a) judge how close f(x) is to 0, or how small the leftover error is; (b) one fixed distance; **(c) the rule of 19, for the root and for the fitted numbers** | **(c)** | The same work as for 19. |
| 21 | **Random draws** | (a) the test of part 63, limit 1 in 100; **(b) count 10 million draws in bins, limit 1 in a million, fixed seeds**; (c) leave draws out | **(b)** | Faults smaller than about 0.1% stay unseen. The draws need an optimised build, or CI gets slow. |
| 22 | **A solver that says "I did not finish"** | **(a) judge its answer like any other; no right answer is wrong, graded medium**; (b) a verdict of its own that does not count as wrong; (c) leave such points out | **(a)** | An honest crate and a silent one are both "wrong"; only the grade tells them apart. |
| 23 | **Problems with several right answers** | **(a) any answer on the full list of right ones counts**; (b) only the one nearest to the start; (c) leave such problems out | **(a)** | A small addition to the harness. The list must be complete, so only problems where that can be proved. |
| 24 | **Three leftovers:** the lambda of `boxcox`, cubic `griddata`, linear programs with tiny sizes | **(a) a limit from where the solvers stop, and no linear programs with sizes under 1e-4**; (b) judge all three as strictly as everything else; (c) leave all three out | **(a)** | Linear programs with tiny sizes stay unchecked, although every solver tried is up to 20% off there. |

Each decision stands on its own; picking (b) for one does not force anything for another.

## Why the current rules do not fit

So far every point has one right answer. mpmath computes it to 50 digits, and a crate is right when it comes within a
tolerance, a very small relative distance such as 1e-13 (13 correct digits). Two kinds of function do not work like that:

- **A solver** searches for its answer step by step and stops when it is "close enough". The caller says how close with a
  number, the *requested accuracy*. That number is a promise about each step, or about the search, and not about the
  final answer. So a sound solver that is asked for 1e-6 may be off by 1e-9 or by 1e-2, depending on the problem.
- **A random draw** has no right value at all. Only the pattern of many draws can be right or wrong.

What does not change: mpmath stays the judge wherever a true value exists; no allowance is taken from what SciPy manages; a
panic, an endless loop or NaN is always wrong; every wrong point needs a finding.

Two words used below: a crate is **blamed** when a rule calls it wrong although it is sound, and **excused** when a rule calls it
right although it is broken. A good rule does neither.

## 18. Differential equations

A differential equation says how fast something changes, for example "y shrinks at the rate y". A solver starts from the
first value and takes many small steps. It keeps the error of *each step* under the requested accuracy, written rtol
(relative) and atol (absolute). The errors of the steps add up, and the equation can shrink or grow them on the way: in a
fading process old errors fade too, in a growing one they grow.

**The trial.** Ten problems whose true end values are known, each solved at three requested accuracies (1e-3, 1e-6, 1e-9) by the six
methods of SciPy and nine from Rust. Twelve of these fifteen are sound. Three are known to be broken: scirs2-integrate's Radau and BDF
(draft finding 110) and LSODA (108). The table counts, over the requests 1e-6 and 1e-9, how often each rule is wrong:

| Rule | Sound runs blamed (of 240) | Broken runs caught (of 60) |
|---|---|---|
| (a) 10 times the request (as in part 63) | 83 | 60 |
| (a) 100 times | 49 | 57 |
| (a) 1,000 times | 24 | 55 |
| (a) 100,000 times | 0 | 52 |
| **(b) 100 times, carried forward** | **2** | **57** |
| (d) 1,000 times, carried forward | 0 | 55 |
| (c) error shrinks at least 10-fold from 1e-6 to 1e-9 (120 and 30 pairs) | 0 | 30 |

- **(a) A fixed multiple of the request.** Simple, but no multiple works. On the Lorenz equations, a famous chaotic problem, tiny
  errors grow by themselves, and SciPy's own RK23 ends 71,000 times the request away. A multiple that excuses that excuses nearly
  everything on the easy problems.
- **(b) The same, carried forward.** For each problem we compute how much an error made at any moment has grown or faded by the
  end. The allowance is 100 times the largest such leftover of one permitted step error: room for about a hundred steps' worth. The sound
  runs stay below 88 of these units, except one. That exception is the drawback: SciPy's BDF method lands at 135 and
  608 units on a swing of 16 full turns that never fades, where small errors all push the same way. A Rust BDF that is just as good would count as wrong
  there. It would be seen, because such points are reviewed by hand, but the rule would be to blame.
- **(c) The error must shrink.** Asking for 1,000 times more accuracy must make the error at least 10 times smaller. No sound
  run failed. It catches a solver that ignores its request, but not one that is always a hundred times worse than asked. It also needs two
  runs that both return a number; all 30 broken ones were caught only because they gave up with an error at 1e-9.
- **(d) As (b) with 1,000.** Blames nothing in the trial, but sees less.

To see what (b) and (d) miss, SciPy's RK45 was damaged on purpose in four ways and run on the same problems (eight of them for the first-step fault):

| Damage | Caught at 1e-6 and 1e-9 with 100 | With 1,000 |
|---|---|---|
| One weight of the formula 1% off | 7 and 9 of 10 | 5 and 9 |
| Its own error estimate 1,000 times too small | 7 and 9 of 10 | 4 and 6 |
| First step never checked (the fault of finding 108) | 8 and 8 of 8 | 7 and 8 |
| One time inside a step wrong (only one problem depends on it much) | 0 and 1 of 10 | 0 and 0 |

**Suggestion: (b)**, asked at 1e-6 and at 1e-9. At 1e-3 a hundredfold allowance is 10% of the answer, which says little. **Main drawback:**
the BDF case above; choose (d) if never blaming a sound method matters more than catching small faults. **Cost:** the growth of errors
comes from a second equation per problem, solved backwards in time, with a test of its own; the runs take a few seconds in all.

## 19. Minimizers

A minimizer looks for the x where a function f is lowest, like the lowest point of a valley. Near the bottom a valley is flat, so a large
step in x hardly changes the height. The caller asks for accuracy in one of three ways: how flat the ground must be (*gradient*, the slope),
how little the height may still change, or how little x may still change.

**The trial.** Seven functions with known lowest points, ten minimizers: BFGS, CG, L-BFGS-B, TNC, Nelder-Mead and Powell from SciPy, BFGS from numeris, L-BFGS, CG and
Nelder-Mead from argmin. 61 of the 70 runs returned an answer and called it finished. All 61 are sound:

| Rule | Sound answers blamed (of 61) | What it would excuse |
|---|---|---|
| (a) x within 1e-6 of the true value | 15 | nothing |
| (b) height within 1e-12 of the lowest | 9 | x off by 0.001 in a long flat valley |
| (c) slope at most the 1e-8 asked for | 1 of 40 that are asked for a slope | a mountain pass, which is flat but no lowest point |
| **(d) distance that the request allows, times 1** | **0** (the closest uses 94% of it) | |

- **(a) One fixed distance** blames SciPy's BFGS on (x - 1)^4 + (y - 2)^2. There the ground is so flat that a slope of 1e-8 already reaches 0.0014 from
  the lowest point.
- **(b) The height only** is fair to flat valleys, but depends on the size of f. If f is multiplied by 1e-10, everything looks finished.
- **(c) The slope only** checks exactly what was promised, but not whether the point is a lowest one. It cannot judge methods that never see a slope.
- **(d) The distance that the request allows.** mpmath works out how far from the true lowest point a point can be that still meets the
  request, plus what the rounding of f hides. The answer may be 10 times that far away. The factor 10 is needed because solvers measure slope and
  change in slightly different ways: SciPy's Box-Cox search in section 24 needs 2.1, a curve fit in section 20 needs 4.3.

The request must be tight enough to say something. On 1e-10 * ((x - 1)^2 + (y - 2)^2) with a slope of 1e-8, all six slope-based solvers
stop at the start, a distance of 2 away, and are right by their promise: rule (d) allows 50. Such a problem is left out, or asked more tightly: **a
problem counts only where the allowed distance is under a thousandth of the answer.** Also left out are starts from which the slope leads
straight to a mountain pass (SciPy's BFGS, CG and L-BFGS-B all stop on one if they start exactly on the line that leads there).

**Suggestion: (d).** **Main drawback:** the rule holds a crate to what was asked, so a crate that offers only a vague request gets a wide limit, and
some problems drop out. **Cost:** the allowed distance is computed per problem in the generator. It fits the format of the array rule (rule C, its *scale* for each
number), so the harness hardly changes.

## 20. Root finders and curve fits

**A root finder** looks for the x where f(x) = 0. **A curve fit** looks for the numbers in a formula, such as a and b in a * exp(-b x),
that bring the curve closest to measured points; it is a minimizer whose "height" is the sum of the squared misses.

**The root trial.** Seven functions, asked for 1e-6 and 1e-12: `brentq` and `bisect` from SciPy, Brent's method from argmin, numeris and roots.

- Under (c) no answer uses more than 70% of the plain allowance, so the factor 10 leaves ample room.
- **(a) f(x) close to 0** excuses a wrong answer when f is small everywhere. For 1e-13 * (x - 0.3), numeris answers 0.0 and
  roots answers 1.0, both "converged", because f is below their limit at every x. With the request as they define it, rule (c) allows a distance of 10 there, so by
  section 19 the problem is left out for these two, while argmin and SciPy, which are asked for a distance in x, are judged on it and are right.
- **(b) One fixed distance** blames sound solvers at a triple root, (x - 1)^3 = 0 written out. Rounding alone makes f unreliable within about
  1.2e-5 of 1, and both of SciPy's methods are 4e-6 to 6e-6 off when asked for 1e-12.

**The fit trial.** Four sets of points (one exact, three with noise): `curve_fit` with two methods, the levenberg-marquardt crate and numeris. Every
fitted number is within 9e-8 of the true one (relative). Judging only the leftover error, option (a), would hide errors in numbers that the data barely pin down. Rule (c)
takes this into account through the *standard error*, the uncertainty that the noise itself causes: the largest miss on the noisy sets is 0.00007 standard errors. The
standard errors that a fit returns are judged too; the squares that SciPy returns (`pcov`) were within 6e-6 of mpmath's. Their limit follows from how the slopes are computed and
is set in part 138.

**Suggestion: (c).** One rule for minimizers, roots and fits is easier to explain and to test than three. **Main drawback:** where a crate has one setting
for both x and f, as roots does, the check can only hold it to that setting. **Cost:** as for 19. Functions without a true root (1/(x - 0.3) changes sign without ever being 0) are left
out; the three Rust solvers return 0.3 there and call it a root.

## 21. Random draws

The crates draw random numbers from a distribution, for example the bell curve. The check draws many and compares how often each range of
values comes up with the exact share, which mpmath computes. Even a perfect sampler is a little off by chance, so a limit is needed: "blame
it only if chance alone would do this once in N tries". A smaller N catches more and blames more often.

**Fixed seeds.** A *seed* is the starting number of a random generator: the same seed gives the same draws. With fixed seeds CI sees the same draws every
time, so a check cannot pass today and fail tomorrow. Chance comes in again only when a crate or the generator changes, for example in the weekly job. The generator must be one that promises
the same draws in later versions: `ChaCha8Rng` does, and `StdRng`, used in part 63, says that it does not.

**False alarms.** 46 runs of the samplers of statrs and rand_distr (12 settings, two seeds, 1 million draws each, then 10 million). With the
limit 1 in 100, a sound sampler was blamed each time: statrs's Beta(0.5, 0.5) at 1 million (chance 1 in 250) and rand_distr's t distribution at 10 million (1 in 220). Neither shows with the other
seed or the other number of draws. That is what the limit means: of 500 such tests, about 5 fail by chance. With 1 in a million it is about 1 in 2,000 that any of the 500 fails.

**What is caught.** Faults put in on purpose, 10 seeds each, 10 million draws, limit 1 in a million. The numbers say how many seeds showed the fault; the last column is the best single test with 1 million draws and 20 seeds:

| Fault | KS test (part 63) | Bins, with extra bins far out | Neighbours | Best test, 1 million draws |
|---|---|---|---|---|
| Spread 0.5% too wide | 10 | 10 | 10 | 0 of 20 |
| Spread 0.1% too wide | 0 | 0 | 0 | 0 of 20 |
| Centre off by 0.005 | 10 | 10 | 10 | 3 of 20 |
| No values beyond 4 | 0 | 10 | 0 | 0 of 20 |
| Values beyond 3.65 pushed 5% too far out | 0 | 10 | 0 | 1 of 20 |
| Each second draw slightly linked to the one before | 0 | 0 | 10 | 0 of 20 |
| t distribution with 5.1 instead of 5 degrees of freedom | 0 | 10 | 3 | 0 of 20 |
| Only 1,000 different values | 0 | 10 | 0 | 20 of 20 |

- **(a) The test of part 63** (Kolmogorov-Smirnov, KS: the largest gap between the drawn and the exact curve) with 1 in 100: blind to the far ends and to links between draws,
  and it blames sound samplers.
- **(b) Bins** (a chi-square test): 200 ranges of equal share, three small ones at each end (down to 1 in 100,000), and a second table for pairs of neighbours. For whole-number distributions one bin per value.
  Always wrong, without any statistics: NaN, a value outside the possible range, and different draws from the same seed.
- **(c) Leave draws out:** no work, but the rows stay unverified, and finding 136 (statrs's Beta returns NaN: 22.5% of the draws at Beta(0.001, 0.001)) would have no check.

One trap found in the trial: Beta(0.05, 0.05) puts an eighth of its draws within 1e-12 of 1, where neighbouring doubles are too far apart for narrow bins. statrs, rand_distr *and* NumPy all
failed there. With one bin for that stretch all three pass, also with 10 million draws (NumPy: 1 million). So bins must be far wider than the gaps between doubles, and the generator has to test that.

**Suggestion: (b).** A failure is repeated with two new seeds before it becomes a finding. **Main drawback:** small faults, such as a spread 0.1% too wide, stay unseen; a pass means "no fault
larger than about half a percent". **Cost:** the 46 runs took 24 seconds in an optimised build, but the unoptimised one takes 14 to 35 times as long, and that is the one `cargo test` uses here, so part 139 has to turn
optimisation on for that one check.

## 22. A solver that says it did not finish

Many solvers return a flag or an error such as "too many steps". Limits on the work are always set so high that a sound solver never meets
them, as for `quad` (conventions, "A function that takes the accuracy as an argument").

What the trials showed: SciPy's CG gave up on 3 of 300 Rosenbrock starts when asked for 1e-12, with answers up to 4e-10 off, and said so. argmin's CG returned an
error on 6 of 7 problems (draft finding 132). scirs2-integrate's three broken methods returned an error on all ten problems at 1e-9, but a wrong number or NaN with
`success = true` on most of them at 1e-6. numeris's BFGS ran out of steps on a simple long valley that SciPy solves.

- **(a) Judge the answer alone.** A right answer passes, whatever the flag says. A missing or wrong one is wrong. The finding is graded *medium* if the solver said so
  and *high* if it claimed success. This is the rule that `quad` already has (question 9), so all solvers would be treated alike.
- **(b) A verdict of its own**, "gave up", that does not count as wrong. Fairer to honest crates, but argmin's CG would then have no fault on record, although it solves almost nothing.
- **(c) Leave the point out.** The dataset would shrink to what the weakest crate can do.

**Suggestion: (a).** **Main drawback:** in the counts an honest failure looks like a silent one; only the finding tells them apart. **Cost:** none, the harness already does this. Finding 132 was
graded high; part 137 grades it again when it gets its dataset.

## 23. Problems with several right answers

Himmelblau's function has four lowest points, all equally low; sin x has a root at every multiple of pi. From 300 random starts on Himmelblau's function, four sound
SciPy methods agreed on the same lowest point only 244 times.

- **(a) Any right answer counts.** The dataset lists all of them, and the answer is compared with the nearest one. Only true lowest points are on the list, no
  mountain passes. A method that promises the lowest point *overall* must find that one.
- **(b) Only the nearest to the start** blames SciPy: CG in 34 of the 300 runs, Nelder-Mead in 38.
- **(c) Leave them out:** the current rule for arrays with several right answers. Safe, but a solver that wanders off to a wrong point is most likely to show it on such problems.

Methods that search at random (`differential_evolution`) fall under this too: 40 fixed seeds, of which at least 28 must find the overall lowest point. A method that succeeds 95% of the time fails this once in
24 million; one that succeeds half the time passes it once in 120. In part 63 SciPy found it in 59 of 60 runs and the basin crate in 60 of 60.

**Suggestion: (a).** **Main drawback:** a missing entry on the list would blame a sound crate, so only problems where the list can be shown to be complete are used. **Cost:** the data format and the harness learn to
hold several right answers for a point.

## 24. Three leftovers

**The lambda that `boxcox` estimates** (question 15). Box-Cox bends skewed data until they look like a bell curve; lambda says how much, and the function picks the
lambda with the highest likelihood. So it is a minimizer upside down, in one number. u-numflow stops at 1e-6 and offers no other request; SciPy asks for about 1.5e-8. On five samples u-numflow was 8e-8 to 3e-6 off and SciPy
8e-9 to 1.5e-5. The two large misses are on data so narrow that lambda hardly matters (standard error 44). Suggested: the rule of section 19 with the
accuracy 1e-6 for every crate, on samples of up to 100 values. Both pass; the largest uses 2.1 of the factor 10.

**Cubic `griddata`** draws a smooth surface through scattered points and finds its slopes by repeating a calculation until the change is below 1e-6. Neither SciPy nor
scirs2-interpolate lets the caller ask for more. Suggested: compare with the limit of the repetition, as the dataset `clough_tocher` does, and allow 1e-6 of the largest height. On surfaces of ordinary height both
are at most 5.3e-8 off. **This would make both wrong on small heights:** the stop is an absolute 1e-6, so with heights around 0.001 they are 6e-6 off, around 1e-6 0.2%, and around 1e-7 or less 3%.
The two agree with each other to 15 digits, so this is SciPy's behaviour copied faithfully; question 7 (data are judged strictly wherever a right answer is possible) says that it still counts.

**Linear programs** find the best mix under limits, such as the most profit from limited material. SciPy's HiGHS and microlp (behind good_lp) treat a limit as kept when it is broken by less than 1e-7. For
"make x + y as large as possible with x up to s, y up to 2s and x + y up to 2.5s" both give 2.5s down to s = 1e-6. At s = 1e-7 both answer 3s, 20% too much. Limits that contradict each other by 5e-8 are "solved" by both. Suggested: keep the strict tolerance of 1e-13, and use only
problems whose sizes and gaps are at least 1e-4, a thousand times the solvers' limit. The dataset that exists (sizes from 1 to 1,000) already does that. Programs with whole-number variables stop at a small gap
between the best answer found and the best one possible; the same idea holds for them: only problems whose best answer wins clearly. `nnls` needs no rule of its own, because its search ends at an exact answer: the array rule covers it.

- **(a) These three limits.** Main drawback: a user with quantities around 1e-8 gets no warning from the reports, so `docs/gap-map.md` has to say it in words.
- **(b) Judge all three as strictly as everything else** (1e-13 or so). Every crate, and SciPy, would be wrong on `boxcox` and `griddata`, and the finding would only say "it stops early".
- **(c) Leave all three out,** as now. No work, no verdict.

**Suggestion: (a).** **Cost:** two small datasets and one sentence in the gap map.

## What follows from an answer

Each rule goes into `docs/conventions.md` with the first dataset that uses it: 18 in part 136, 19, 22 and 23 in part 137, 20 in part 138, 21 in part 139. The
Box-Cox lambda joins part 137, and `griddata` and the linear programs part 140. Until a question is answered, the parts that need it wait, and the others go on.

## What the trials showed about the crates

Not findings: nothing here has gone through the checklist in `findings/README.md`. Leads for the later parts:

- **numeris 0.7.1 `brent`** (part 138): with its default setting it answers 0.0 for the root of 1e-13 * (x - 0.3) and reports success. With `f_tol` = 0 and `x_tol` = 1e-12 it runs out of steps at a
  root near 3.3e7, where neighbouring doubles are 7e-9 apart; SciPy and argmin add that gap to the request.
- **roots 0.0.8 `find_root_brent`** (part 138): one setting for x and f, so the same root comes out as 1.0.
- **numeris 0.7.1 `minimize_bfgs`** (part 137): no result within 5,000 steps on (x - 1)^2 + 1e-6 (y - 2)^2 from (0, 0).
- **argmin 0.11.0 CG** (part 137): an error on 6 of 7 functions, as in draft finding 132.
- **scirs2-integrate 0.6.6** (part 136): Radau, BDF and LSODA as in 108 and 110. Its RK45, RK23 and DOP853, and numeris's RKTS54, RKV87 and RODAS4, are sound on all ten problems.
- **scirs2-interpolate 0.6.6 cubic `griddata`** (part 140): the loss on small heights above, shared with SciPy.
- **statrs 0.19.1 `Beta`** (part 139): the NaN of draft finding 136, at Beta(0.001, 0.001) only. rand_distr 0.6.0 is right at all its settings.

## How the numbers were made

Scratch programs outside the repository, not committed (rule 6). SciPy 1.18.1, NumPy 2.5.4 and mpmath 1.4.1 from `reference/uv.lock`, Rust 1.97.0. Crates:
scirs2-integrate and scirs2-interpolate 0.6.6, numeris 0.7.1, statrs 0.19.1, rand_distr 0.6.0 with rand 0.10.5 and rand_chacha 0.10.0, good_lp 1.16.0 with microlp 0.9.0, u-numflow 0.17.0, argmin 0.11.0,
levenberg-marquardt 0.15.0, roots 0.0.8. basin, rmpfit, peroxide and scirs2-optimize from the gap map were not run. True values: mpmath at two precisions that round to the same doubles.

**Differential equations.** atol = rtol / 1000; judged at the end of the range. The problems, all starting at t = 0:

| Problem | Equation | Start | End |
|---|---|---|---|
| fading | y' = -y | 1 | 5 |
| growing | y' = y | 1 | 10 |
| S-curve | y' = y (1 - y) | 0.01 | 10 |
| swing, short and long | y'' = -y | 1, speed 0 | 10 and 100 |
| stiff | y' = -1000 (y - cos t) - sin t | 1 | 10 |
| stiff pair | y1' = 998 y1 + 1998 y2, y2' = -999 y1 - 1999 y2 | 1, 0 | 5 |
| near blow-up | y' = y^2 | 1 | 0.99 |
| orbit | Kepler's problem, eccentricity 0.5 | (0.5, 0), speed (0, sqrt 3) | 20 |
| chaotic | Lorenz, 10, 28, 8/3 | (1, 1, 1) | 15 |

Closed forms everywhere except the last (`mpmath.odefun` at 30 and 40 digits). The allowance (b) for output i is 100 times the largest value, over all times s, of
sum_j |P_ij(s)| rtol |y_j(s)|, plus 100 times the same with atol. P_ij(s) is the change of output i at the end per change of y_j at time s, from the adjoint equation solved backwards (4,001 times; two
correct digits are enough). Rust limits: 100,000 steps for scirs2-integrate, 3,000,000 for numeris. The damaged RK45: weight 3 times 1.01 with weight 4 making up the sum; error weights divided by 1,000; an Euler step of 5% of the range
first (not run on the two stiff problems); node 4 at 0.9 instead of 0.8.

**Minimizers.** Rosenbrock from (-1.2, 1); Beale from (1, 1); from (0, 0): (x-1)^2 + c (y-2)^2 with c = 1e-6, the same with c = 1 times 1e-10 and plus 1000, (x-1)^4 + (y-2)^2, Himmelblau. Requests: slope 1e-8 (exact slopes supplied; L-BFGS-B
with ftol 1e-16, TNC with ftol = xtol = 0), Nelder-Mead and Powell with 1e-8 in x and 1e-16 in f, argmin's Nelder-Mead with a standard deviation of 1e-16. Allowed distance: the row sums of the absolute inverse of the matrix of second
derivatives times 1e-8, or sqrt(2 (1e-16 + 4 2^-52 |f|) times its diagonal); solved directly for the fourth power. The nine other runs: seven errors (six from argmin's CG, one from numeris), TNC on Rosenbrock (1.3e-6 off) and
argmin's CG on the function times 1e-10 (right), both saying that they had not converged. Random starts: `default_rng(11602)` in [-2, 2]^2 (Rosenbrock, BFGS and CG at 1e-8 and 1e-12), `default_rng(11603)` in [-5, 5]^2 (Himmelblau, default settings).
The mountain pass: x^4 / 4 - x^2 / 2 + y^2 from (0, 1).

**Roots.** x^2 - 2 on [0, 2], cos x - x, 1e-13 (x - 0.3) and 1e10 (x - 0.3) on [0, 1], x - 1e8 / 3 on [0, 1e8], x^3 - 3 x^2 + 3 x - 1 on [0, 2.5], sin x on [1, 10] (every solver finds 3 pi). SciPy with rtol 1e-15. Allowance: the request, 2^-51 |x|, and the rounding of f
carried to x, with the stop on f of numeris and roots carried the same way.

**Fits.** 40 points on [0, 4], `default_rng(11601)`: 2.5 exp(-1.3 x) + 0.5 with noise 0.05 and without, 2 exp(-x) + exp(-3 x) with noise 0.001, 2 exp(-x) + exp(-1.5 x) with noise 1e-6; Gauss-Newton in mpmath to 40 digits. Allowed: the standard error times
sqrt(ftol (n - p)), with ftol 1e-12 and 1.49e-8.

**Draws.** Faults on NumPy's bell curve (t: `standard_t(5.1)`; 1,000 values: uniform), seeds 11605000 and up. The four sound tests were also run on 4,000 samples of 100,000 draws (seeds 11604000 and up): 0.9% to 1.2% fell below 1 in 100, as they should. Rust: seeds 116 and 117,
normal (0, 1) and (3, 2), uniform, chi-squared (3, 0.5), t (5, 1.5), Beta (2, 5), (0.5, 0.5), (0.05, 0.05), (0.001, 0.001), (1000, 1000); bin shares from mpmath at the double edges.

**Leftovers.** Box-Cox: `default_rng(11610).lognormal(1, 0.5, 30)`, `default_rng(11611).gamma(3, 2, 100)`, the squares of 1 to 20, 100 to 101.9 in steps of 0.1, and 1, 2, 4, 7, 11; u-numflow on [-2, 2] and [-5, 5]. `griddata`: 10, 40, 200 and 1,000 random points,
`default_rng(11620 + n)`, three surfaces, 200 queries; limit: SciPy's interpolator with tol 1e-15; small heights: `default_rng(11660)`, 40 points.
