# Change log: `robert` branch (streamlining / performance / bug fixes)

Base commit: `2c36ea4` (RSiena 1.6.14, "Merge pull request #155").
Line numbers are those of the **new** file unless marked "old".

## Current state (after Step 32)

The steps below are in the order they were made; some were later changed or
taken back. This is what the package does now.

**Default call (no `nbrNodes`, or `useCluster = FALSE`).** Serial, with the
same random numbers as the original package. The results are those of the
original package, with two exceptions:
- Step 13 fixed two bugs, and that changes results for these effects only:
  `avDeg`, and the `sameXTransTrip` / `diffXTransTrip` / `sameXTransRecTrip` /
  `diffXTransRecTrip` family with non-integer covariates.
- The continuous behaviour model (ex4) differs in the last bits (≤ 7e-12),
  because of the fast `exp` of Step 6.

It is faster: s50 by ×2.2 (network), ×2.7 (network + behaviour) and ×2.6 (ML)
(Benchmark B.2). The speed-ups come from these steps, all bit-identical:
- Steps 1, 3: exception-safe entry points, the type-B loop guard.
- Steps 4–8, 11, 12: hot-path and batched effect contributions, covariate
  access.
- Steps 15, 18.2, 18.3: incremental ML `setStateBefore`, the ML probability of
  one alter, fewer copies.
- Step 19: `reformatDerivs` in base matrices, `getScores` through the parsed
  specs.
- Step 21: shared helpers, no `Rprintf` off R's thread.
- Step 22: less duplicated code (one helper for the two-step path loops,
  `WorkerPool::runTasks`), and the profiler removed.

**New argument value.** `returnDeps` also takes a whole number k: only k
evenly spaced phase 3 simulations are kept, with estimates identical to
`returnDeps = TRUE` (Step 23). `TRUE` and `FALSE` work as before.

**Bayesian estimation (multiSiena 1.2.40) is part of the package** (Steps
24, 25): `multi_siena` and its helpers, without a second package. The
integration alone is identical to multiSiena 1.2.40. On this branch it
computes the same Markov chain as multiSiena, but the random-number paths
differ, because last-bit differences (Step 6) flip eigenvectors in
`mvrnorm` (25.5). It is ×1.45 faster serially. Each MCMC step makes one `.Call` for the
chain steps of all groups and periods and reuses log likelihoods: 3
instead of 4 per step. `nbrNodes >= 2` runs the groups and periods in
threads; before, it stopped with an error. `prevBayes` works; before, it
stopped with an error.
Optional adaptive direction sampling (`set_algorithm_mcmc(adsChains = K)`,
K >= 4; Step 26): a population of K chains with differential evolution
proposals; results over all chains together; also with `prevBayes`.
Step 27 changed the sampler (results within MCMC error, not identical):
scale factors adapted during prewarming/warming instead of `improveMH`
(default `nImproveMH = 0`), proposal covariances from the warming draws,
rates on the log scale, Cholesky draws, a joint shift of mu and all
theta_j, the chains simulated with the current parameters (bug 12), and the
ADS chains in one threaded call. ESS per minute ×2.5 (median) and ×3.3 (mu
of the rate) for the usual algorithm against Step 26 (27.10). Fallback:
branch `robert-checkpoint-ads`, library `dev/verify/lib_checkpoint`.
Final benchmark against multiSiena 1.2.40 (27.11): ×2.25 faster serially,
×5.6 with 4 threads (the original could only run serially); minimum ESS per minute ×5.3 serially, ×18 (usual) and
×25 (ADS) with 4 threads; posterior means within Monte Carlo error.
Step 28: groups may have different numbers of periods (latent rates for the
periods a group does not have), and potential bug 18 is fixed (mu and Sigma
from the right rates when groups have 2 or more periods; this changes
results for such data; one period per group is unchanged).
Step 29: potential bug 19 fixed (rates paired by variable and period in
print / summary and in the starting values), and errors found in a read of
all Bayesian functions fixed (no change of results where they worked).

**With `nbrNodes = k >= 2` (and `useCluster = TRUE` for `siena07`), no `cl`.**
The work runs in k threads in the same process. There are no options, no
arguments and no messages about threads (Step 20).
- Method of moments: the simulations of a phase 2 step / phase 1 and 3
  iteration are run in k threads, one random stream per simulated period
  (Steps 9, 10). Phase 2 uses the Step 10 scaling of gain and subphase
  lengths. The old rule did not converge for larger k (Step 10.3).
- ML: the periods of every ML iteration run in threads, and phase 3 runs k
  independent chains per period (Steps 17, 18). With k > number of periods,
  phases 1–2 run k chains in all, spread over the periods and averaged per
  period; with at least 2 chains for every period phase 2 is shortened by
  the Step 10 scaling (Step 32).
- The results are reproducible for a given seed and k. Compared with the
  original package's PSOCK run, the random numbers differ, so the results
  agree within Monte Carlo error.
- s50, against the original with the same nbrNodes (its PSOCK cluster;
  Step 30): k = 4 ×3.4 (network), ×2.5 (network + behaviour, with twice the
  phase 2 simulations of the original rule); ML k = 2 ×2.7 (the original
  allows at most k = 2 here). Against the original serial run, k = 4 is
  ×4.9, ×4.1 and ×5.4 (ML), which mixes code speed and cores.
- Every option runs in the threads (Step 31): finite differences (the
  simulations repeated with their own seeds), chains, change contributions,
  actor statistics, the chain store, `lrt`, `phase2imp`, the likelihoods of
  stored chains (`getLikelihoods`), and `storeScores` in `multi_siena`. Only
  the parallel-testing seed and a FRAN other than `simstats0c` / `maxlikec`
  still use a PSOCK cluster.

**With a cluster in `cl`.** PSOCK as in the original package. Phase 3 is sent
in chunks (Step 2), and phase 2 uses the Step 10 scaling.

**Taken back or superseded:**
- Step 9's `options(RSiena.threads)`, Step 10's `RSiena.nodeThreads` and
  `RSiena.nodeScaling = "legacy"`, and the hidden `x$parallelChunkSize` /
  `x$mlBatchSize`: all removed (Step 20).
- Step 16's threads by default, and Step 17's 8 ML chains by default: taken
  back in Steps 18 and 19. There is no parallelization without `nbrNodes`.
- Compiler flags / PGO: an experiment only; the Makevars are unchanged.
- `tests/newparallel.*` are as in the original package; `man/siena.Rd`
  differs only in the `returnDeps` documentation (Step 23).
- Step 4's built-in profiler (`Profiler.h`): removed in Step 22.
- The `byGroup` / `onlyLoglik` arguments of `maxlikec`, `mlPeriod` and
  `initializeFRAN` (used by no code since multiSiena's MCMC got its own
  entry points): removed in Step 31.

**Not changed:**
- The "Potential bugs" below. They are left for the maintainers, except the
  two fixed in Step 13 and, at the user's request, 12 (Step 27.6), 18
  (Step 28) and 19 (Step 29); 17 went with the rewrite of Step 27.5; 20-24
  (errors and wrong checks, no results affected) were fixed in Step 29.
- The commented-out settings code in
  `NetworkVariable::calculateTieFlipProbabilities`.

**Verification references:** `dev/verify/baseline_v2.rds` (original package)
and `dev/verify/dev_step14_v2.rds`. Every step since 14 is IDENTICAL to the
latter. The libraries are `dev/verify/lib_baseline` (original) and
`dev/verify/lib_dev` (current). For multi_siena: `dev/verify/
multi_base_1.2.40.rds` (multiSiena 1.2.40, library
`dev/verify/lib_multi_baseline`) and `dev/verify/multi_dev_plain.rds` (this
branch with the unchanged integration).

## How results are verified

* `dev/verify/run_examples.R <lib> <out.rds>` runs the examples of `?siena07`
  (man/siena.Rd) plus five extra models, and saves theta, se, covtheta,
  tconv, sf, sf2, dfra, scores, sims etc.:
  * `ex1_siena_cond`, `ex2_siena07_cond`, `ex3_siena_uncond`,
    `ex4_continuous`, `ex5_ML_missing` — the help-page examples
  * `x6_s50_beh` — s50 network + behaviour, selection/influence, 3 waves
  * `x7_s50_ML` — maximum likelihood on s50 (exercises ML derivatives)
  * `x8_parallel2` — `nbrNodes = 2` (PSOCK cluster, `useCluster = TRUE`)
  * `x9_parallel_findiff` — 2 nodes, finite-difference derivatives
  * `x10_symmetric_B` — undirected network, model type 4 (BFORCE)
* `dev/verify/compare.R a.rds b.rds` reports the max absolute difference per
  run (threshold 1e-10) and elapsed times.
* `dev/verify/baseline.rds`: results of the unmodified package (built from
  `git archive 2c36ea4` into `dev/verify/lib_baseline`).
  The baseline was run twice: both runs are **identical**, including the
  parallel run, so any difference later is caused by a code change.
  Elapsed times vary up to 2x between identical runs (machine load), so
  timings are only indicative.

* `dev/verify/bench_parallel.R <lib> <nodes> <n3>` times a multi-process
  estimation on s50 (3 waves, transTrip).

**Note on the parallel test cases.** The old `siena07()` ignores `nbrNodes`
unless `useCluster = TRUE` is also given (its default is FALSE; `siena()`
sets it automatically). The first version of `x8_parallel2` therefore ran
serially. It now uses `useCluster = TRUE`, and `x9_parallel_findiff`
(finite differences, 2 nodes) was added. Both were re-run twice on the
baseline library: identical.

| Step | Result vs baseline |
|---|---|
| 1 (exception safety, small fixes) | all runs IDENTICAL |
| 2 (chunked parallel phase 3) | all 9 runs IDENTICAL |
| 3 (model-type-B loop guard, R fix) | all 10 runs IDENTICAL |
| 4 (profiler, hot-path loop invariants) | all 10 runs IDENTICAL |
| 5 (batched effect contributions) | all 10 runs IDENTICAL |
| 6 (fast exp, fused logits, network copy) | 9 IDENTICAL, ex4 CLOSE (max diff 7e-12) |
| 7 (behaviour memo, scores, fused statistics) | 9 IDENTICAL, ex4 CLOSE; bench_large within 6e-13 |
| 8 (skip unused stores, outAct/transRecTrip batch) | 9 IDENTICAL, ex4 CLOSE; bench_large within 6e-13 |
| 9 (threaded simulation; default off) | threads=1: 9 IDENTICAL, ex4 CLOSE; threads>1: independent of thread count, within Monte Carlo error (see 9.6) |
| 10 (nbrNodes as threads, phase 2 scaling, threaded returnDeps) | without nbrNodes: 9 IDENTICAL, ex4 CLOSE; PSOCK + `RSiena.nodeScaling="legacy"`: x8, x9 IDENTICAL; default x8/x9 within Monte Carlo error (see 10.6) |
| 11 (covariate access, inPopX/outActX family) | all 10 runs IDENTICAL to step 10; `cov_effects_check.R` (MoM and ML) IDENTICAL; bench_large with covariate effects IDENTICAL |
| 12 (batched activity, triad, distance-2, two-network, interaction effects) | all 10 runs IDENTICAL to step 10; `effects_identity.R` (5 groups, 110 effects) and an ML run IDENTICAL; bench_large `tri` IDENTICAL |
| 13 (**bug fixes that change results**: avDeg, sameXTransTrip family) | all 10 runs IDENTICAL to step 12; `effects_identity.R`: 4 groups IDENTICAL, the group with avDeg differs (intended); sameXTransTrip family IDENTICAL for integer covariates, different for non-integer ones (intended) |
| 14 (development check of all effects; no change to the estimation code) | ex1, x6, x7 IDENTICAL to step 13 (only a new `.Call` entry point was added) |
| 15 (incremental ML `setStateBefore`, contiguous tie-flip logits; new reference runs with n3 = 1000) | all 10 runs IDENTICAL to step 14 (new settings); `ml_check.R` (3 ML models) IDENTICAL; `effects_identity.R` IDENTICAL; bench_large IDENTICAL |
| 16 (**threads on by default**: other random numbers) | with `options(RSiena.threads = 1)`: all 10 runs IDENTICAL to step 14; default: within Monte Carlo error (see 16.4) |
| 17 (**ML phase 3 with 8 independent chains in threads**: other random numbers) | with `RSiena.threads = 1`: IDENTICAL (`ml_check.R`, run_examples); default: theta unchanged (phase 3 does not change it), se within Monte Carlo error (see 17.4) |
| 18 (ML: chains = `nbrNodes`, all ML iterations threaded by period; single-alter ML probability; fewer network copies in the statistics) | with `RSiena.threads = 1`: all 10 runs, `ml_check.R`, `effects_identity.R` and the new `missing_check.R` IDENTICAL to step 17; default ML: theta and se within Monte Carlo error (see 18.4) |
| Benchmark (s50, default `siena07()`; no code change) | serial theta identical to the original; default within Monte Carlo error; speed-up × 2.2–2.7 serially; with nbrNodes see Step 30 (equal cores) |
| 19 (**no threads unless the user asks**: default serial again; `reformatDerivs` in base matrices; `getScores` through the parsed specs) | default: run_examples (10 runs), `ml_check.R`, `effects_identity.R`, `missing_check.R` IDENTICAL to the serial references; ML with `nbrNodes = 4` IDENTICAL to Step 18 (see 19.4) |
| 20 (**no thread options**: threads exactly when nbrNodes >= 2; options `RSiena.threads`, `RSiena.nodeThreads`, `RSiena.nodeScaling`, the hidden `x$parallelChunkSize`/`x$mlBatchSize`, the Report lines and the Rd paragraph removed) | run_examples (10 runs), `ml_check.R`, `effects_identity.R`, `missing_check.R` IDENTICAL; ML `nbrNodes = 4` IDENTICAL to Step 18/19; s50 benchmark with `nbrNodes = 4` IDENTICAL to Step 19 (see 20.3) |
| 21 (no `Rprintf` off R's thread; one per-period core for the serial and threaded entry points; dev/verify cleaned) | run_examples (10 runs), `ml_check.R`, `effects_identity.R`, `missing_check.R`, ML `nbrNodes = 4`, s50 benchmark with `nbrNodes = 4` IDENTICAL to Step 20; PSOCK via `cl` and `tests/newparallel.R` OK (see 21.4) |
| 22 (two-step path helper for 12 batched functions; `WorkerPool::runTasks`; one node scaling factor; profiler removed) | run_examples, `ml_check.R`, `effects_identity.R` (all 25 affected effects), `missing_check.R`, ML `nbrNodes = 4`, s50 `nbrNodes = 4` IDENTICAL to Step 21 (see 22.5) |
| 23 (`returnDeps = k`: keep k evenly spaced phase 3 simulations) | `TRUE`/`FALSE` paths: run_examples, `ml_check.R`, `missing_check.R` IDENTICAL; `returndeps_check.R`: estimates with k IDENTICAL to `TRUE`, kept sims IDENTICAL to the corresponding ones of `TRUE`, in all five ways of running (see 23.3) |
| 24 (multiSiena 1.2.40 integrated unchanged) | on the original RSiena: every entry of `multi_baseline.R` IDENTICAL to multiSiena 1.2.40 (see 24.4) |
| 25 (multi_siena: chain steps and log likelihoods in one `.Call`, cached log likelihoods, threads for `nbrNodes`, `prevBayes` crash fixed) | serial: IDENTICAL to the unchanged integration (Step 24); threads: independent of `nbrNodes` and reproducible; against multiSiena the same chain (paths identical to 1e-14 with rounded proposal covariances; see 25.5); run_examples (10 runs) IDENTICAL to Step 14 |
| 31 (every option in threads with `nbrNodes`: finite differences, chains, change contributions, chain store, `lrt`, `phase2imp`, `storeScores`; `byGroup`/`onlyLoglik` removed; `lrt` crash fixed) | against Step 30: run_examples 9 IDENTICAL, x9 (finite differences, 2 nodes, now threads) within Monte Carlo error; `ml_check.R`, `missing_check.R`, `effects_identity.R`, `multi_baseline.R` IDENTICAL; new `threads_options.R`: all checks OK (see 31.4) |
| 32 (ML phases 1-2: extra chains per period with nbrNodes > periods, averaged; phase 2 shortened when every period has >= 2 chains) | serial and nbrNodes <= periods IDENTICAL to Step 31; 4 nodes on s50 within Monte Carlo error, x1.2 faster; 3 nodes, options and two groups run (see 32.4) |

---

## Potential bugs (for the maintainers; NOT changed)

All of these are in the original code (base commit `2c36ea4`). None was
changed, because fixing them changes results; they are to be discussed with
the maintainers. Most were found with the checker of Step 14
(`dev/verify/effects_check.R`); the check numbers below come from it.
"Contribution" is what the simulation uses for a change, and s_i is the
effect as defined in the manual. Line numbers are those of the current
`robert` branch.

**Reproduction with the original package.** `dev/verify/bugs_repro.R`
reproduces every bug below (except the definition questions that need a
particular configuration) with RSiena **1.6.14** (base commit `2c36ea4`)
and, for 9-14, multiSiena 1.2.40, using only their own functions:
```
Rscript dev/verify/bugs_repro.R <lib with RSiena 1.6.14> [<lib with multiSiena 1.2.40>]
```
Method: `RSiena:::getChangeContributions(data, effects)` gives the
contributions the simulation uses; the change of s_i comes from the C++
actor statistics (`getTargets`, `returnActorStatistics = TRUE`: data whose
second observation is the first one with and without the tie i→j), or for
behavior from the manual's formula, which is first checked against the C++
statistic. Controls (density, transTrip, inPop) agree on all toggles. Output
on 1.6.14: bugs 1, 2 (totSimPopAlt, avSimPopAlt), 3 (avAltPop, totAltPop),
4, 5, 5a, 6 (inPopX, outActX, reciPop), 7 (simXTransTrip), 9-16 all print
"BUG REPRODUCED".

### A. Clear bugs (the code does not do what its own comments, its statistic and the manual say)

1. **totSim, totSimPopAlt: centering constant in the change contribution.**
   `src/model/effects/SimilarityEffect.cpp:158-161`
   (`calculateChangeContribution`). For the total (non-average) version,
   `outDegree(actor) * similarityMean()` is subtracted from the change
   contribution. The centering term x_i+ · mean-similarity of
   s_i = Σ_j x_ij (sim_ij − mean) does not depend on z_i, so it cancels in
   s_i(z_i + d) − s_i(z_i). As it is, an up step and a down step both get an
   extra −x_i+ · mean-similarity, i.e. a degree-weighted penalty on any
   change. In the check, contribution and change differ by exactly
   x_i+ · mean-similarity (6.07); c(z, +1) + c(z+1, −1) = 12.1 instead of 0.
   avSim (`laverage`) does not have this branch and is correct.
   *Suggested fix:* delete lines 158-161 (the egoStatistic centering at
   line 230 is correct and stays).
   *Effect:* totSim is a common influence effect; its estimates (and those
   correlated with it, e.g. the behavior shape effects) would change.

2. **avSimPopAlt, totSimPopAlt: "equal" alters counted as "higher".**
   `src/model/effects/NetworkDependentBehaviorEffect.cpp:384-388`
   (`computeOutRow`). For alters with the same value as ego, the code adds
   the alter's in-degree to `lnumberAlterHigherPop` instead of
   `lnumberAlterEqualPop` (which is never incremented). The popularity
   version of the similarity contribution (`SimilarityEffect.cpp:95-120`)
   therefore uses wrong counts. Noted already in Step 7.
   *Suggested fix:* `lnumberAlterEqualPop[i] += pNetwork->inDegree(j);`
   in the equal branch.

3. **avAltPop, totAltPop: contribution has the wrong sign for down steps.**
   `src/model/effects/AverageAlterEffect.cpp:63-81`
   (`calculateChangeContribution`, branch `lalterPopularity`). The
   contribution starts at `totalAlterValue(actor)`, adds
   Σ_j x_ij z_j x_+j, and is never multiplied by `difference`. The change of
   s_i = z_i x_i+^{-1} Σ_j x_ij x_+j z_j for z_i → z_i + d is
   d · x_i+^{-1} Σ_j x_ij x_+j z_j. So the code gives the same sign for
   d = +1 and d = −1 and adds an extra Σ_j x_ij z_j. In the check, the ratio
   contribution / change is about −1.1.
   *Suggested fix:* start from 0 in this branch and multiply the sum by
   `difference` (as the non-popularity branch does).

4. **avXAltDist2 family: ego's behavior subtracted from a covariate total.**
   `src/model/effects/AltersDist2CovariateAverageEffect.cpp:73` and
   `src/model/effects/AltersInDist2CovariateAverageEffect.cpp:74`
   (8 effects: avXAltDist2, totXAltDist2, avTXAltDist2, totAXAltDist2 and
   the `InAltDist2` versions). To exclude ego from alter j's total of the
   covariate V, the code subtracts `this->centeredValue(actor)`, which is
   ego's **behavior** value, instead of ego's **covariate** value
   (`this->covariateValue(actor)`). The contribution then depends on z_i,
   although s_i = z_i · (average over alters of V at distance 2) is linear
   in z_i. (In the similar effects avAltDist2 etc.,
   `AverageAlterDist2Effect.cpp:78`, the variable is the behavior itself,
   so there it is right.)
   *Suggested fix:* `covariateValue(actor)` in both places (centered as
   `totalAlterValue` is).

5. **settingSizeActInv computes log(size); its inverse branch divides in
   integers.** `src/model/effects/SettingSizeEffect.cpp:36` sets
   `levalLog` when the effect parameter is 0, and `egoStatistic` (line 109)
   tests `levalLog` before `linv`. `settingSizeActInv` has parm 0 in
   `allEffects.csv`, so its statistic is that of `settingSizeActLog`,
   while its contribution (lines 62, 86, which use the `linv` flag) is
   1/(c+1): statistic and contribution are of different functions. (Reproduced: sizes 8, 13, 2 give 2.079, 2.565,
   0.693.) If the branch were reached, line 119 computes
   `statistic = 1/(size+1);` with `int size`, which is 0 for every size ≥ 1.
   *Suggested fix:* test `linv` first, and use `1.0/(size+1)`.

15. **No settings model can be specified (crash).** `R/sienaDataCreate.r:1691`
   (`describeTheSetting`): `rownames(dts) <- 1:seq_len(dtsn)` with `dtsn`
   a character vector. `getEffects` calls this for every variable with
   settings (`createSettings`) and stops with "argument must be coercible
   to non-negative integer". *Suggested fix:* `seq_along(dtsn)`. Not
   changed; the reproduction script works around it to reach bug 5.

16. **quad_cc: wrong change contribution.**
   `src/model/effects/QuadraticShapeCcEffect.cpp:42` returns
   `(2 * value(actor) - currentMean + difference) * difference`; the change
   of s_i = (z_i − z̄)² is `(2 * (value(actor) - currentMean) + difference)
   * difference` (up to the 1/n change of z̄ itself, bug 8). `value()` is the
   raw behavior, so the error is d · z̄: 2.88 for s50 drinking, against a
   contribution of order 1. (This was listed under bug 8 as an
   approximation; the reproduction showed it is not.)
   *Suggested fix:* `2 * (this->value(actor) - currentMean)`.
   (`AverageAlterCcEffect` was checked: its centering is right.)

5a. **Maximum likelihood with `returnDeps = TRUE`: the rate scores are 0.**
   (Found in Step 23; also in the original package.) `mlPeriod`
   (`src/siena07models.cpp:1422`) calls `pMLSimulation->gotoLastState()` for
   the returned dependent variables *before* `getScores` (line 1474). Going
   to the last state resets the variables, and with them the rate scores,
   so the scores of the basic rate parameters in `sf` are exactly 0 in every
   iteration, phases 1 and 3. The scores of the other effects are not
   changed. `mlChainsThreaded` (line 1738, before `computeMLScores` at 1743)
   has the same order.
   *Consequence:* with `maxlike = TRUE`, `returnDeps = TRUE` gives other rate
   estimates and standard errors than `returnDeps = FALSE`. On s50 (3 waves,
   transTrip, n3 = 200, seed 77), max |Δθ| is 1.41. The phase 3 `sf` have
   mean 0 and sd 0 for the rates, against sd ≈ 2.6 with `FALSE`.
   *Suggested fix:* compute the scores before `gotoLastState` (move the
   `returnDeps` block after `getScores` / `computeMLScores`).

### B. Questions of definition (code and manual differ; possibly by design)

6. **Generic effects whose contribution is an alter function in the
   current state.** For `GenericNetworkEffect`s, the contribution of tie
   i→j is f(j) evaluated in the current network, whether or not the tie
   i→j exists. For the effects below this is not the change of the s_i
   given in the manual: it differs depending on whether the tie exists
   (check A) and/or on the order of changes (check B).
   - inPopX (manual: s_i = Σ_j x_ij Σ_h x_hj v_h): off by v_i when the tie
     does not exist (`CovariateDegreeFunction.cpp:66`);
   - outActX (manual: s_i = x_i+ Σ_h x_ih v_h): the contribution is
     W_i = Σ_h x_ih v_h, the change of s_i is W_i + (x_i+ + 1) v_j;
   - also reciPop, reciPopSqrt, simDist2, sameXReciAct, diffXReciAct,
     homXTransRecTrip, toAny, homXOutAct2.
7. **Effects that use only part of the change** (like the elementary effect
   transTrip1, but documented as evaluation effects): simXTransTrip,
   crossXOutAct, sameXTransRecTrip, diffXTransRecTrip, sameXWClosure,
   diffXWClosure, from.w.ind. The contribution counts only the
   configurations in which i→j closes the configuration, not those in which
   it is another leg.
8. **Small approximations in behavior effects:** quad_cc (besides bug 16), avAlt_cc,
   totAlt_cc, indegAvGroup, indegTotGroup ignore that the contemporaneous
   mean (or group value) changes with z_i itself (an error of order 1/n).
   `constant`: the contribution is −1 for every change, but the statistic
   is −|z_i − z_i(start of period)| (a proxy).

### C. multi_siena (from multiSiena 1.2.40; Steps 24, 25)

These were found while integrating and checking multiSiena. They are in
multiSiena 1.2.40 itself. Line numbers are those of `R/multi_siena.r`
on the `robert` branch.

9. **`nbrNodes >= 2` stopped with "subscript out of bounds".** multiSiena's
   `maxlikec` (its `R/maxlikec.r:80`, called as `z$FRAN` from `MCMCcycle`)
   runs the rows of `callGrid` with `parRapply`, which concatenates the
   per-row result lists into one list, so `lapply(anss, "[[", 7)` (line 101)
   fails. `getProbabilitiesFromC` (line 273) has the same pattern.
   *Superseded:* `nbrNodes` now means threads (Step
   25.3), and no cluster is made.
10. **`prevBayes` stopped with "object 'endPhase1' not found".** `endPhase1`
    and `endPhase2` were only computed in the warming branch, which
    `prevBayes` skips. *Fixed* (Step 25.3, lines 1206-1211). Only a crash
    was fixed: the values are those the warming branch computes.
11. **`storeAll = TRUE` stops with "subscript out of bounds"** (lines
    36-52, 78-86). `zm$accepts` is nGroup × nrunMH, while `z$acceptances`
    is numberRows × nGroup, so they are transposed. Also, `numberRows <-
    nmain * nrunMHBatches` leaves out the warming rows, which `z$sub` counts.
    *Not changed:* the storage layout has to be decided first.
12. **Stale `thetaMat` in the MH steps of the chains** (line 275).
    `zsmall <<- makeZsmall(z)` is made once per `MCMCcycle`, before the
    `nrunMH` loop. The chains are then always run with the `thetaMat` of
    the start of the cycle, although `sampleVaryingParameters` updates
    `z$thetaMat` within the loop. The MH steps for the networks use
    parameters up to `nrunMH - 1` updates old. The log likelihoods use the
    current `z$thetaMat`. This may be intended (it saves copying), but it is
    not the textbook Gibbs scheme. *Fixed in Step 27.6* (user's request).
13. **`nwarm <<- 5` and `nmain <<- 5 + nwarm`** in `initializeBayes` (lines
    2318-2319) assign into the user's global environment, not into
    `multi_siena`'s variables. The minimum values are therefore never
    applied. *Not changed:* applying them changes results for small
    `nwarm` / `nmain`.
14. **Minor:** `browser()` calls on error branches (lines 190, 223, 550)
    would stop a batch run in the debugger. `acceptsEta <<-` wrote into the
    global environment; it was fixed in Step 25.3 with no change of results.
17. **`nSampRates >= 1` doubled the non-rate parameters in the proposal.**
    In `sampleVaryingParameters` with `onlyRates`, `tmp` kept the current
    values of the non-rate parameters (only the rate coordinates were
    replaced by the random change), and `thetaOld + thetaChanges` then added
    them to themselves. *Fixed in Step 27.5* (by the rewrite of the
    proposals; affects only `nSampRates >= 1`, default 0).
18. **mu and Sigma from the wrong rates when groups have more than one
    period** (`sampleMuSigma`, lines 1406 and 1411; the starting `muTemp`,
    3274 and 3282). `matrix(z$thetaMat[!is.na(z$thetaMat)], nGroup, ...)`
    assumes that every block of nGroup non-NA values (taken column by
    column) is one parameter across the groups. The rate columns are group
    by group (g1 p1, g1 p2, g2 p1, ...), each with one non-NA value, so with
    P >= 2 periods per group the first P rows of `Thetas` mix groups and
    periods. Checked with 4 groups of 3 waves: "rate 1" = (g1p1, g1p2, g2p1,
    g2p2), "rate 2" = (g3p1, g3p2, g4p1, g4p2); the other parameters are
    correct (the G·P rate values fill exactly the first P blocks). So mu of
    the rates reflects halves of the groups rather than periods, Sigma of
    the rates (variances, and covariances with the other effects, which pair
    different groups) is wrong, and the groupwise rates are shrunk towards
    these values. One period per group is not affected. Possible fix:
    `Thetas <- sapply(1:z$nGroup, function(i) {x <- z$thetaMat[i, ];
    x[!is.na(x)]})[z$randomParametersInGroup, ]` (the order the prior in
    `sampleVaryingParameters` uses). *Fixed in Step 28.2* (user's request;
    changes results for groups with 2 or more periods).
19. **Rates paired in the wrong order with 2 or more dependent variables and
    2 or more periods** (`averageTheta`, `R/multi_siena.r:1545`;
    `averageTheta.last`, `sdTheta.last`, `credValues`, `R/sienaprint.r:913,
    973, 1059`; the truncation of the starting rates, `R/multi_siena.r:3380-
    3385`). The rate columns of `thetaMat` are variable-major (for each
    dependent variable the rates of all groups and periods, then its
    effects), but `ratePositions[[g]]` lists the group's rates period-major
    (period 1 variable 1, period 1 variable 2, period 2 variable 1, ...).
    The code pairs the k-th element of `ratePositions[[g]]` with the k-th
    rate slot of the groupwise vector, so e.g. "rate of variable 1, period 2"
    receives the value of variable 2, period 1. Effects: the printed
    averages of the groupwise rates (print / summary) are swapped between
    variables and periods, and the starting rates are truncated at the bound
    of another rate. The estimation itself (the MCMC steps, mu, Sigma) uses
    the right columns. Found in Step 28. *Fixed in Step 29* (user's
    request): everything pairs by dependent variable and period
    (`bayesRateMap`); also the averaging of incidental rates.
20. **`summary` stopped when `priorSigEta` was given** (`R/multiprint.r`
    295): `x$priorPrecEta` does not exist ("replacement has length zero").
    *Fixed in Step 29* (`priorInfoEta`).
21. **`priorSigEta` with exactly one non-varying effect stopped**
    (`initializeBayes`, 2974): `priorPrec[fixedInObjective,
    fixedInObjective][i,i] <-` on a 1 x 1 submatrix, dropped to a number.
    *Fixed in Step 29* (explicit position; the same values otherwise).
22. **`multi_glue` with `priorRatesFromData = 2`** (3962): `consider[z1$rates]`
    used a field that does not exist, so the data-dependent rate priors
    of the two objects had to be equal and gluing stopped. *Fixed in Step
    29* (`ratesInVarying`).
23. **`getNames`** (`R/bayesTest.r` 278): `length(... <= 1)` instead of
    `length(...) <= 1`, so " (period 1)" was always removed from the first
    rate name, also with several periods (then "rate", "rate (period 2)").
    *Fixed in Step 29* (labels of `extract_sienaBayesFit` /
    `extract_posteriorMeans` only).
24. **Length check of `priorMu` / `priorSigma` used the rates of group 2**
    (`initializeBayes`, 2485): wrong with different numbers of periods
    (Step 28) and with one group. *Fixed in Step 29* (the group with the
    most rates). Similarly the positions of the prior in the starting
    values (`objectiveInRandom`, 2956) used group 1 (fixed with
    the reference group; the same with equal periods).
25. **`PartialBayesResult.RData` is written even with `saveFreq = 0`**
    (`multi_siena`, the `savePartial()` after phase 2, line 2323): a file in
    the working directory that the user did not ask for. *Not changed*
    (behaviour of the original; found in Step 29).
26. **The startup estimate may exceed the bound that is checked right
    after it.** `initializeBayes` estimates the start values with
    `siena(..., thetaBound = Inf)` (lines 2703, 2722), but the following
    `initializeFRAN` (line 2018; `R/initializeFRAN.r:372-380`) sets
    `z$thetaBound <- 50`, as `z` has none, and stops with "thetaBound in the
    call of siena07 should be set higher" when a start value is larger; the
    user cannot pass a bound to `multi_siena`. Seen with ten 5-actor groups
    (`dev/verify/threads_options.R`, section 6): serially with seeds 1 and
    7, with `nbrNodes = 2` with seeds 2, 3, 42 and 123; also on HEAD before
    Step 31, and the same code is in multiSiena 1.2.40. *Not changed* (found
    in Step 31).

Not bugs (checked): the documented elementary effects (transTrip1/2,
XWX1/2, cl.XWX1/2, gwesp*, the `_ego` effects, inPop_dya, Jin, Jout), and
effects whose target statistic only counts configurations differently (e.g.
cycle3 counts each cycle once). For MoM, any target statistic gives
consistent estimates, so these only matter for interpretation.

Fixed on this branch (Step 13): avDeg (integer division `2/n`) and the
sameXTransTrip family (`int` argument truncating covariate differences).
Also fixed (Step 31, a crash only): ML with `lrt = TRUE` always stopped at
the end of phase 3 (`R/phase3.r:480`, `.Call("clearStoredChains", ...)` by
name while `R_forceSymbols` is on).
---

## Step 1 — exception-safe C++ entry points and small bug fixes

### 1.1 Exception-safe `.Call` entry points (bug B1)
**Files:** `src/init.cpp` (new lines 13–54, 64);
`src/siena07setup.cpp` (old 66–68 removed); `src/siena07utilities.cpp`
(old 107–124 removed, `Rterminate`); `src/siena07utilities.h` (old 47–51).

**Why.** About 240 `throw` statements exist in the C++ code, but no entry
point called from R caught them. The package relied on
`std::set_terminate(Rterminate)`, where `Rterminate` called `Rf_error`
from inside the terminate handler. That is undefined behaviour; it was
installed only once `setupData` had run, and only caught `std::exception`.

**What.** A template `SafeCall<&f>::call` wraps every registered routine
(registration macro `CALLDEF` in `init.cpp`). It catches all exceptions,
copies the message to a stack buffer, ends the `catch` block (so all C++
objects are destroyed), and then calls
`Rf_error("<message> (exception in RSiena C++ code)")`. None of the 23 entry
functions needed to change; R names (`C_forwardModel` etc.) are unchanged.

**Check.** Forcing "more than 1000000 steps" (rate fixed at 1e6) gives a
normal R error with the new build, and the R session continues.

### 1.2 Errors deep in the simulation now `throw` instead of `Rf_error`
**File:** `src/model/EpochSimulation.cpp` lines 353–356, 362–363 (runEpoch),
634–635 (updateContinuousVariablesAndScores).

**Why.** `Rf_error` longjmps over all C++ frames, so destructors (for
example the simulation objects owned by `forwardModel`) never run and memory
leaks. Now that 1.1 exists, a `throw` unwinds the stack properly and still
reaches R as an error. The message text is unchanged apart from the suffix;
nothing in `R/` matches on it.

### 1.3 RAII for simulation objects in the entry points (bug B2)
**Files:** `src/siena07models.cpp` lines 259–261 (`forwardModel`,
`EpochSimulation`), 517–519 (`mlPeriod`, `MLSimulation`), 825–831
(`getChainProbabilities`); `src/siena07setup.cpp` lines 993–995
(`mlMakeChains`). Matching `delete` statements removed (old 444, 770, 909,
1077).

**Why.** `new`/`delete` pairs leaked on any error. `std::unique_ptr` frees
them on every exit path. In `getChainProbabilities` the index check (which
can call `Rf_error`) now comes before the allocation.

### 1.4 Memory leak in `mlInitializeSubProcesses` (new bug, found while editing)
**File:** `src/siena07setup.cpp` lines 1148–1151.

**Why.** `makeChainFromList` returns a `new Chain`, and `Model::chainStore`
stores a *copy* (`Model.cpp` line 760), so the original was never freed:
one leaked chain per period per ML sub-process start. It is now held in a
`std::unique_ptr`.

### 1.5 Invalidated iterator in `deleteData`
**File:** `src/siena07setup.cpp` lines 519–524.

**Why.** `pGroupData->erase(it)` invalidates `it`, which was then used
again (undefined behaviour that happened to work with the vector layout).
Replaced by a range-for that deletes each `Data`, then the vector.

### 1.6 Map copied on every derivative lookup (bug B3, performance)
**File:** `src/model/EpochSimulation.cpp` line 837–839.

**Why.** `derivative(e1, e2)` did
`const map<...> effect1Map = iter->second;`, which copied the whole inner
map on each call, and it is called K² times per ministep in
`accumulateDerivatives`. It is now a `const &`.

### 1.7 `addDerivative` (single map lookup)
**Files:** `src/model/EpochSimulation.cpp` lines 967–976 (new method),
`src/model/EpochSimulation.h` lines 85–86;
`src/model/variables/NetworkVariable.cpp` lines 2530–2531, 2571–2572;
`src/model/variables/BehaviorVariable.cpp` lines 949–950, 998–999.

**Why.** The pattern `derivative(a, b, derivative(a, b) + x)` did two map
lookups and a copy per update. `lderivatives[a][b] += x` gives exactly the
same floating-point result (a missing entry is 0, and 0 + x == x) with one
lookup.

### 1.8 `derivative(pEffect)` always returned an empty map (bug)
**File:** `src/model/EpochSimulation.cpp` lines 950–956.

**Why.** Inside the `if`, a new local `effectMap` shadowed the outer one, so
the function always returned an empty map. The only caller
(`siena07internals.cpp` `getScores`) stored the result in an unused variable
`deriv`. That unused copy is removed (old lines 2237–2240); the getter now
returns the found map.

### 1.9 `calculateLikelihood` checked the wrong value (bug B4)
**File:** `src/model/EpochSimulation.cpp` lines 860–862, 888–891, old 935–936.

**Why.** `if (!R_finite(pMiniStep->logChoiceProbability()))` ran after the
loop, when `pMiniStep` is the dummy last ministep, so the check never fired.
It now checks `loglik`. The unused `nActors` array is removed, and `counts`
is a `std::vector` (no manual `delete[]`).

### 1.10 Dead `STANDALONE` code removed (bug B6)
**Files:** `src/utils/Random.cpp` (old 51–53, 62–64, 74–76, 87–89);
`src/model/EpochSimulation.cpp` (old 353–371, 490–501).

**Why.** `STANDALONE` was for `SienaProfile.cpp`, which no longer exists.
With it defined, `nextExponential`, `nextGamma`, `nextNormal` and
`normalDensity` would have had no return statement (undefined behaviour).

### 1.11 `getChainProbabilities`: dead derivative branches (B7)
**File:** `src/siena07models.cpp` lines 836–880.

**Why.** `deriv` was hard-coded to 0, so all `if (deriv)` branches were
dead, and `rdff` was a possibly uninitialized pointer. Removed; the return
value is unchanged (element 2 stays NULL).

### 1.12 `mlPeriod`: needless `Rf_duplicate` (B8)
**File:** `src/siena07models.cpp` lines 665–676.

**Why.** `getChainDFPlus` / `getChainList` return freshly allocated objects,
so duplicating them only doubled the memory used for returned chains.

### 1.13 Build hygiene
* `src/Makevars.win` removed from the git index (`git rm --cached`). It is
  generated by `configure.win` from `src/sources.list` and is already listed
  in `.gitignore`. The committed copy was stale: it had two `SOURCES =` lines
  and the second, outdated one won.
* `.Rbuildignore`: added `^dev$` so the verification scripts are not built
  into the package.
* `.gitignore`: added `dev/verify/lib_*/` (locally built libraries).

---

## Step 2 — chunked parallel phase 3 (P1)

**Files:** `R/simstatsc.r` lines 170–180 (new `simstats0cChunk`);
`R/phase3.r` lines 640–652 (set-up in `doPhase1or3Iterations`) and
795–810 (replaces old line 782, the per-iteration `clusterCall`).

**Why.** In parallel phase 3, each iteration made one `clusterCall` per
batch, so every worker ran **one** simulation per round trip, and `zsmall`
and `xsmall` were serialized again each time. Phase-3 simulations are
independent at fixed theta, so this was pure overhead.

**What.** Workers now run up to `chunkSize` simulations per call
(`simstats0cChunk`, default 25; can be overridden with
`x$parallelChunkSize`). The master buffers the results and takes one batch
per loop iteration, so every store (`sf`, `sf2`, `ssc`, `sims`, `ntim`,
...), the result order and the displays are unchanged.

**Why the results are bit-identical.** Each worker has its own L'Ecuyer
stream (`clusterSetRNGStream`). Running k simulations in one call uses that
stream in exactly the same order as k separate calls, and nothing else uses
the workers' random numbers in between.

**Not chunked** (the old per-batch code is kept) when the master must act
between simulations: finite differences (`FinDiff.method`, which stores and
restores seeds), maximum likelihood, `thetaFromFile`, `lrt`, and phase 1.

**Known side effect.** In phase 3 the display frequency (`writefreq`) is
set from the time between iterations 2 and 11. With buffering that time is
almost zero, so in batch mode fewer "Phase 3 Iteration ... Progress" lines
are printed. Results are not affected.

**Measured** (4 nodes, s50 3 waves + transTrip, n3 = 4000, nsub = 1, two
runs each, `bench_parallel.R` / phase timing):

| | baseline | step 2 |
|---|---|---|
| `clusterCall` round trips | 1066 | 106 |
| phase 3 time | 3.77 s | 2.68 s (−29%) |
| total `siena07` time | 4.94 s | 3.86 s |
| theta, se | — | identical |

The gain is largest for small or fast models, where communication
dominates; for big networks the simulations themselves dominate.

---

## Step 3 — model-type-B loop guard (B5) and an R fix (B11)

### 3.1 Possible endless loop in `calculateModelTypeBProbabilities`
**File:** `src/model/variables/NetworkVariable.cpp` lines 2196, 2213–2223
(old 2224–2225 removed).

**Why.** For undirected networks with model types B (BFORCE, BAGREE,
BJOINT), the alter is drawn in proportion to `rate(i)` and redrawn
`while (alter == ego)`. The loop ran whenever more than one actor was
*permitted*, but if no actor other than ego has a positive rate (for example
when all others are inactive), it can never end.

**What.** The loop now also requires `otherRates > 0` (total rate minus
ego's). If not, alter stays ego, which is handled as "no change" by the
existing code below it. When the guard is not triggered the random draws
are exactly as before. `cumulativeRates` is now a `std::vector` instead of
`new[]`/`delete[]`.

**Test added.** `x10_symmetric_B`: undirected s50 (symmetrized), 3 waves,
`modelType = 4` (BFORCE), transTriads. Baseline run twice (identical); the
new build is identical.

### 3.2 `effectsDocumentation.r` line 124
`class(equality) == "character"` → `!isTRUE(equality)`, the standard way
to test an `all.equal` result (avoids comparing `class()` with `==`).

### Deliberately not changed
* Vectors grown with `c()` / `rbind()` in loops (`phase2.r` lines 290, 307;
  `phase3.r` lines 776, 778). They only run with rare options (`phase2imp`,
  `returnThetas`, `lrt`). Pre-allocating would change what is stored when an
  estimation stops early, for a negligible gain.
* Phase 2 parallel: theta changes every Robbins–Monro iteration, so
  simulations cannot be batched without changing the algorithm.

---

## Step 4 — profiling and hot-path optimizations

All changes in this step keep every floating-point operation in the same
order (same `+=` sequence, same `max`/`exp`/sum/division), so the results are
bit-identical. Verified: `dev/verify/dev_step4.rds` vs `baseline.rds`, all
10 runs IDENTICAL.

### 4.1 Built-in profiler (`src/utils/Profiler.h`, new)
**Why.** We need to know where simulation time goes before optimizing.
**What.** With `-DSIENA_PROFILE` (for example
`$env:PKG_CPPFLAGS="-DSIENA_PROFILE"` before `R CMD INSTALL`),
`SIENA_PROFILE_SCOPE("name")` times the enclosing scope with
`std::chrono::steady_clock` and adds the result to a global registry. When
the DLL is unloaded, the registry writes a table (calls, total seconds,
µs per call) to the file named in `SIENA_PROFILE_OUT`. Without the define
the macro is empty, so normal builds have zero overhead.
Scopes were added in: `EpochSimulation.cpp` (runEpoch, runStep,
calculateRates, chooseActor, accumulateRateScores), `DependentVariable.cpp`
(calculateRates), `NetworkVariable.cpp` (makeChange, preprocessEgo,
calculatePermissibleChanges, calculateTieFlipContributions,
calculateTieFlipProbabilities, accumulateScores, accumulateDerivatives,
probability), `BehaviorVariable.cpp` (makeChange, calculateProbabilities,
probability, accumulateDerivatives), `MLSimulation.cpp` (MLStep,
updateProbabilities), `StatisticCalculator.cpp` (calculateStatistics),
`Cache.cpp` (initialize) and `siena07models.cpp` (forwardModel, mlPeriod).

**Profile before step 4** (`x6` = MoM network + behaviour, `x7` = ML):

| scope | x6 | x7 (ML) |
|---|---|---|
| forwardModel / mlPeriod | 8.7 s | 64.3 s |
| Net::tieFlipProbabilities | 5.21 s | 46.2 s (17.1M calls) |
| of which tieFlipContributions | 2.09 s | 13.3 s |
| of which permissibleChanges | 0.24 s | 3.7 s |
| remaining probability loops | ≈2.8 s | ≈28.7 s (≈1.7 µs/call) |
| Cache::initialize | 0.37 s | 2.35 s |

The effect calculations themselves were *not* the main cost. Most of the
time went to per-alter, per-effect overhead in the loops that combine
contributions into probabilities.

### 4.2 `Cache.cpp`: map copied by value (bug-like inefficiency)
**File:** `src/model/tables/Cache.cpp`, `pTwoNetworkCache` and `initialize`.
`map<const Network *, TwoNetworkCache *> cacheMap = iter->second;` copied a
whole `std::map` on each lookup. It is now a reference (`&`). Both functions
only read the map, so behaviour is unchanged.

### 4.3 `Network` range checks: no `std::string` on the fast path
**Files:** `src/network/Network.h` lines 98–118, `src/network/Network.cpp`
(old `checkSenderRange`/`checkReceiverRange`, including the `std::string`
overload).
**Why.** `tieValue`, `inTies`, `hasEdge`, `inDegree`, ... called
`checkReceiverRange(i, std::string("..."))`. That built a heap string on
*every* call, even though the check almost never fails.
**What.** The checks are now inline in the header and only compare
integers. On failure they call the out-of-line `[[noreturn]]`
`throwSenderRange`/`throwReceiverRange`, which build the same message
(`message + suffix + ": "` prefix) only then. Callers pass `const char *`
literals. The overload `inTies(int, const char *)` replaces the
`std::string` one. Error texts are unchanged.

### 4.4 `NetworkVariable::calculatePermissibleChanges` (lines 838–870)
`stepType() > -1`, `oneModeNetwork()`, `!upOnly(period)` and
`!downOnly(period) && outDegree(ego) < maxDegree()` are loop-invariant and
are now computed once before the alter loop instead of once per alter.
`Rf_error("size of iterator != size setting")` (line 854) became
`throw logic_error(...)`, so it unwinds through `SafeCall` (step 1) instead
of longjmp-ing past destructors. `#include <stdexcept>` was added (line 12).

### 4.5 `NetworkVariable::calculateTieFlipProbabilities` (from line 1222)
**Why.** For every permitted alter and every effect, the loop called
`this->pEvaluationFunction()->rEffects()[i]` (2 out-of-line calls),
`this->pSimulation()->pModel()->needChangeContributions()` (2 out-of-line
calls) and, for creation alters, `this->stepType()` twice. All of these are
constant during the call.
**What.** Before the loops: references to the three effect vectors, the
`needChangeContributions` flag, `curStepType` and `addUniversalOffset`
(`stepType == 0 || stepType >= 2`). Inside the loop, the alter's row of each
contribution array is held in a local `const double *`. The arithmetic
`contribution += parameter * contribution[alter][i]` is in the same order
as before.
`calculateTieFlipContributions` (line 948): the per-alter `stepType()` test
was replaced by `permIter != 0`, which is equivalent there.

### Measured effect (serial, same machine, `run_examples.R`)

| run | baseline | step 4 |
|---|---|---|
| x6_s50_beh (MoM, network + behaviour) | 8.36 s | 6.78 s (−19%) |
| x7_s50_ML (ML) | 66.25 s | 53.10 s (−20%) |
| ex4_continuous | 1.16 s | 1.05 s |
| x10_symmetric_B | 0.82 s | 0.75 s |

### Next candidates (from the profile)
* `calculateTieFlipContributions`: one virtual `calculateContribution` call
  per alter per effect. Batch per effect (loop over alters inside the
  effect) to cut virtual dispatch.
* `Cache::initialize` (ML: 2.35 s): avoid re-initialising unchanged caches.
* `EpochSimulation::chooseActor`: cumulative rates are rebuilt every step,
  even when the rates are constant.
* ML: `MLStep` makes about 40 probability calls per step. Many recompute
  the same ego's contributions after an unrelated change.

---

## Step 5 — batched (effect-major) network effect contributions

Verified: `dev/verify/dev_step5.rds` vs `baseline.rds`, all 10 runs
IDENTICAL.

### 5.1 New batched interface
**Files:** `src/model/effects/NetworkEffect.h` / `.cpp`.
* `virtual void calculateContributions(const int * alters, int count,
  double * out) const` sets `out[k]` to the contribution for `alters[k]`.
  The default implementation (`NetworkEffect.cpp`) calls the virtual
  `calculateContribution` per alter, so every effect works unchanged.
* Macros `SIENA_DECLARE_NETWORK_BATCH_CONTRIBUTIONS` (in the class) and
  `SIENA_NETWORK_BATCH_CONTRIBUTIONS(Cls)` (in the `.cpp`) define an
  override that loops over the *qualified* `Cls::calculateContribution`.
  That is a direct call the compiler can inline, so there is no virtual
  dispatch per alter.
  **Rule:** use them only for classes from which nothing derives. In a
  derived class the qualified call would bypass an override.
* `inTieExists` / `outTieExists` moved from `NetworkEffect.cpp` into the
  header as inline functions (they are called per alter). `NetworkEffect.h`
  now includes `model/tables/NetworkCache.h`.

### 5.2 `ConfigurationTable::values()`
**Files:** `src/model/tables/ConfigurationTable.h/.cpp`,
`EgocentricConfigurationTable.h/.cpp`.
New virtual `const int * values()` returns the whole table after the same
"recalculate if stale" check as `get(i)`. Batched effects do one virtual
call per batch instead of one `get` per alter.

### 5.3 `NetworkVariable::calculateTieFlipContributions` (lines 944–1084)
**Before:** for each alter, for each effect, a virtual
`calculateContribution(alter)`.
**After:**
1. One pass over the alters, in the same order (all alters, or the
   setting's permitted steps). It writes the NaN / 0 entries exactly as
   before and collects three alter lists:
   * evaluation: `permitted && (twoMode || alter != ego)`
   * endowment: `permitted && outTie`
   * creation: `permitted && !outTie && (twoMode || alter != ego)`
2. For each effect, one `calculateContributions` call over its list. The
   sign handling is as before: evaluation is negated for withdrawals and
   endowment is always negated.

Scratch lists and buffer are new members (`NetworkVariable.h`:
`levaluationAlters`, `lendowmentAlters`, `lcreationAlters`,
`lcontributionBuffer`). They are sized once, so nothing is allocated per
call.

**Why results are identical.** Each contribution is a pure function of the
current state (network, caches, covariates, ego). Effects only read it, and
the lazily computed configuration tables are deterministic. Only the order
of the independent calls changes; each stored value is computed the same
way.

The `Rf_error` in this loop ("permitted iter length != settings permitted
size") became `throw logic_error`, after deleting the iterator.

### 5.4 Overrides for frequently used effects
* Generic macro (direct inlined call): `DensityEffect`, `ReciprocityEffect`,
  `IndegreePopularityEffect`, `CovariateAlterEffect`, `CovariateEgoEffect`,
  `CovariateSimilarityEffect`.
* Hand-written, with one table fetch per batch: `TransitiveTripletsEffect`
  (two-path and in-star tables), `ThreeCyclesEffect` (reverse two-path),
  `TransitiveTriadsEffect` (two-path). These return early when
  `count == 0`, so the tables are not computed when no alter needs them.
None of these classes has subclasses (checked with grep for
`public <Class>`). Other effects use the default implementation and still
benefit from the effect-major loop.

### Measured effect

| | step 4 | step 5 |
|---|---|---|
| `Net::tieFlipContributions`, x7 (profiled) | 12.67 s | 9.41 s (−26%) |
| `Net::tieFlipContributions`, x6 (profiled) | 2.01 s | 1.42 s (−29%) |
| x6_s50_beh total (normal build) | 6.78 s | 6.27 s |
| x7_s50_ML total (normal build) | 53.10 s | 49.03 s |
| vs. original baseline | | x6 −25%, x7 −26% |

### Where the time is now (x7, profiled)
`tieFlipProbabilities` is 37.7 s, of which contributions 9.4 s, permissible
changes and preprocessing about 1.9 s. Most of the remaining ~26 s is the
`exp` per alter and the normalisation. There are 17.1M calls with 50 alters
each, so about 860M `exp` calls. `exp` cannot be replaced without changing
results in the last bits. The real gain for ML is algorithmic:
`MLSimulation` recomputes the whole distribution of an ego for every
probability it needs.

---

## Step 6 — fast exp, fused logits, cheaper network reset

From this step on the requirement is **agreement to 2 decimals**
(estimates within 0.005), not bit-identity. `compare.R` now reports
IDENTICAL (all fields within 1e-10), CLOSE (theta/se/rate within the
tolerance, default 0.005; optional 3rd argument) or DIFFERS.
Verified: `dev/verify/dev_step6.rds`, 9 runs IDENTICAL, `ex4_continuous`
CLOSE (theta differs by 3e-13, se by 7e-12).

### 6.1 `fastExp` (`src/utils/FastMath.h`, new) — not bit-identical
**Why.** A micro-benchmark (g++ -O2, Rtools45) showed `std::exp` from
the Windows UCRT costs **26.6 ns** per call. x7 makes about 860M `exp`
calls (17M probability calculations × 50 alters), which is about 23 s.
**What.** Cephes-style exp: exact range reduction with ln2 split in two,
a rational approximation, and scaling by 2^k through the exponent bits.
It costs **4.4 ns**, with a maximum relative error of 3e-16 on [-700, 0]
(1–2 ulp). Arguments outside (-708, 709), NaN and ±Inf go to `std::exp`.
**Used in:** `NetworkVariable::calculateTieFlipProbabilities` (lines
1454, 1469) and `BehaviorVariable::calculateProbabilities` (lines 489,
493, 495). Rare uses of `exp` (ML acceptance ratios, rates, SDE) are
unchanged.

### 6.2 Normalisation by reciprocal (`NetworkVariable.cpp` line 1492)
`p[alter] /= total` per alter became `p[alter] *= 1/total`. Not
bit-identical; it differs by at most the last bit.

### 6.3 Fused logits (`NetworkVariable.cpp` lines 1001, 1050–1095, 1358)
`calculateTieFlipContributions` now also accumulates
`logit[alter] += parameter * contribution` while it stores the
contributions (new member `ltieFlipLogits`). The per-alter order is
unchanged: evaluation effects in order, then endowment or creation, so
the sums are bit-identical. `calculateTieFlipProbabilities` reads the
logit and only adds the settings `universalOffset`, instead of re-reading
every contribution row and multiplying by the parameters again. The old
code path is kept for `needChangeContributions` (returnChangeContributions),
which also fills the change-contribution map.

### 6.4 `Network::operator=` / `OneModeNetwork::operator=` reuse storage
**Why.** In ML every Metropolis–Hastings step calls `resetVariables`,
which assigns the observed network to the simulated one. The old
assignment cleared every map, freed and reallocated both map arrays (and
the reciprocal-degree array) and inserted every tie again, so every tie
cost one heap allocation. Profile: `setStateBefore` was 5.4 s of 38 s in
x7, and `resetVariables` 2.5 s of that.
**What.** `Network.cpp` line 90: when the dimensions are equal, each map
is assigned in place (`lpOutTies[i] = rNetwork.lpOutTies[i]`). libstdc++
reuses the existing tree nodes, so this needs few allocations. The general
path is kept for different dimensions. `OneModeNetwork.cpp`: the
reciprocal-degree array is reallocated only when n changes. The result is
identical.

### 6.5 More profiler scopes
`MLSimulation.cpp`: setStateBefore, resetVariables, permute,
insertPermute, deletePermute, move, insertDiagonal, cancelDiagonal.

### Measured effect (normal build, same machine)

| run | baseline | step 5 | step 6 |
|---|---|---|---|
| x6_s50_beh | 8.36 s | 6.27 s | 4.98 s (−40% vs baseline) |
| x7_s50_ML | 66.25 s | 49.03 s | 29.47 s (−56% vs baseline) |
| ex4_continuous | 1.16 s | 1.11 s | 0.84 s |

Profile x7 after 6.1 (profiled build, so slower): probability calls
24.1 s, of which contributions 9.1 s; `setStateBefore` 5.4 s;
`Cache::initialize` 2.3 s; `permissibleChanges` 1.5 s;
`Epoch::calculateRates` 1.4 s.
---

## Step 7 — large-network hot spots (all bit-identical)

New benchmark `dev/verify/bench_large.R`: synthetic network with n = 300
(clustered, 3 waves), a behaviour variable (5 levels) and a covariate. It
has 14 network effects (`transTrip`, `transRecTrip`, `cycle3`, `inPop`,
`outAct`, `gwespFF`, and `egoX`/`altX`/`simX` for x and beh) and the
behaviour effects `avSim` and `totAlt`. MoM, nsub = 1, n3 = 200.
The s50 examples hid these costs because there the alter loops are short.

Profile before step 7 (n3 = 100, profiled build): `forwardModel` 32.8 s,
of which `StatisticCalculator::calculateStatistics` **13.0 s** (12 ms per
call) and `Beh::calculateProbabilities` **7.2 s** (35 µs per call).

Verified: `dev_step7.rds`, 9 runs IDENTICAL and ex4 CLOSE (as in step 6).
`bench_large` baseline vs step 7: max |Δtheta| = 3e-15,
max |Δse| = 6e-13.

### 7.1 `NetworkDependentBehaviorEffect`: lazy, memoised alter statistics
**Files:** `src/model/effects/NetworkDependentBehaviorEffect.h/.cpp`
(`resetMemo` line 211, `preprocessEgo` 305, `computeOutRow` 353,
`computeInRow` 400; accessors above them).
**Problem.** `preprocessEgo(ego)` recomputed `totalAlterValue`,
`totalInAlterValue` and the six `numberAlter*` counts **for all n actors**
on every call, although they do not depend on the ego. That is O(n + ties)
per ministep for every network-dependent behaviour effect (avAlt, avSim,
totAlt, totSim, ...). In the statistics it is O(n·(n + ties)), because
`evaluationStatistic` calls `preprocessEgo` for every ego.
**Fix.** `preprocessEgo` compares the state with a snapshot: network
pointer, its `modificationCount`, and a copy of the n behaviour values.
Only if something changed does a new epoch start. Each accessor computes
row i on first use in an epoch (`computeOutRow` / `computeInRow` contain
the old loop bodies unchanged). Rows are only computed for the actors
actually requested: usually only the ego, and for the distance-2 effects
its alters. All callers call `preprocessEgo` before using the accessors
(BehaviorVariable: preprocessEgo, then contributions; BehaviorEffect
statistics: preprocessEgo per ego).
**Effect.** `Beh::calculateProbabilities` 35 µs → **0.66 µs**.
`calculateBehaviorStatistics` 9.75 ms → **0.13 ms** per call.
**Pre-existing bug flagged, not changed:** in the "equal" branch the alter
in-degree is added to `lnumberAlterHigherPop`, and `lnumberAlterEqualPop`
is never incremented. `SimilarityEffect` uses these counts for its
popularity-weighted variants. Fixing it would change results for those
effects, so this needs a decision.

### 7.2 `NetworkVariable::accumulateScores` (from line 1580)
The loops for the expected score, Σ_j p_j c[j][i], ran effect-outer and
alter-inner. That reads the contribution rows `[j][i]` with a stride, once
per effect, and does two `std::map` lookups for the score per effect. Now
there is one pass over the alters j, and each row is read sequentially
into per-effect accumulators. For each effect the subtractions happen in
the same order of j, so the scores are identical. The NaN checks are done
once at the end (NaN propagates, so the outcome is the same; the error
text no longer names j).

### 7.3 `NetworkEffect::evaluationStatistics` (NetworkEffect.cpp line 219) and `StatisticCalculator` (line 616)
Network evaluation statistics were computed effect by effect, and each
effect re-initialised the shared `Cache` for every ego: n × effects cache
initialisations, each recomputing the egocentric tables. The new static
helper runs ego-outer, effect-inner: one `Cache::initialize` per ego, and
the configuration tables are shared between effects. Hooks and the sums
per effect are unchanged: `initializeStatisticCalculation`, then per ego
`preprocessEgo`, `onNextEgo`, `egoStatistic`, then `cleanup`. It falls
back to the per-effect path if the effects do not share network and cache.
It is used when `countStaticChangeContributions` is off (normal
estimation); the sienaRI path is unchanged. No network effect overrides
`statistic()`/`evaluationStatistic()` (checked with grep). Any effect that
does so in future must not go through this helper.

### 7.4 Small items
* `NetworkCache::initialize`: the clearing loops called the out-of-line
  `Network::m()`/`n()` per iteration. Bounds are now hoisted and the loops
  use `std::fill` (memset).
* `Network::n()`, `m()`, `tieCount()` are now inline in `Network.h`.

### Measured effect (normal build; the machine was also running another
parallel R job, so absolute times vary)

| run | baseline | step 6 | step 7 |
|---|---|---|---|
| bench_large (n=300, n3=200) | 48.36 s | — | **10.39 s** (4.7×) |
| x6_s50_beh | 8.36 s | 4.98 s | 3.64 s |
| x7_s50_ML | 66.25 s | 29.47 s | 27.25 s |
| x10_symmetric_B | 0.82 s | 0.75 s | 0.56 s |
---

## Step 8 — skip unused contribution stores, two more batched effects

Verified: `dev_step8.rds`, 9 runs IDENTICAL, ex4 CLOSE.
`bench_large` vs baseline: max |Δtheta| = 3e-15, max |Δse| = 6e-13.

### 8.1 Per-effect profile (`Profiler.h`: `SIENA_PROFILE_DYNAMIC_SCOPE`)
A scope with a run-time name, used once per effect batch in
`calculateTieFlipContributions` ("NetEff::<effectName>"). It does a map
lookup per use, so it is profiling-only (empty in normal builds). On
bench_large it showed that the effects themselves were only about half of
`tieFlipContributions`. The rest was bookkeeping, mostly scattered stores
into the per-alter contribution rows.

### 8.2 Contribution rows only stored when someone reads them
`NetworkVariable::calculateTieFlipContributions`: the rows
`l{evaluation,endowment,creation}EffectContribution[alter][i]` are read
only by `accumulateScores` (needScores), `accumulateDerivatives`
(needDerivatives) and the returnChangeContributions path. The new flag
`storeContributions = needScores || needDerivatives ||
needChangeContributions` skips the NaN/0 fills and the stores otherwise,
e.g. in phase 2 and in ML proposals. The logits (6.3) are still
accumulated. Results are unchanged.

### 8.3 Batched overrides: `OutdegreeActivityEffect` (outAct) and `TransitiveReciprocatedTripletsEffect` (transRecTrip)
outAct reads the ego's out-degree once per batch instead of once per
alter. transRecTrip fetches the two-path and RB tables once
(`ConfigurationTable::values()`). The expressions are the same as in
`calculateContribution`. Neither class has subclasses.

### Tried and reverted
Skipping the normalisation of the tie-flip probability vector in ML
(`probability()` only needs one entry): no measurable gain (x7 27.8 s vs
27.3 s), so it was reverted to keep the code simple.

### Timings (normal build; another R job was running on the machine)

| run | baseline | step 7 | step 8 |
|---|---|---|---|
| bench_large (n3=200) | 48.36 s | 10.39 s | 9.96 s |
| x6_s50_beh | 8.36 s | 3.64 s | 3.53 s |
| x7_s50_ML | 66.25 s | 27.25 s | 27.49 s |

---

## Step 9 — threaded forward simulation (opt-in: `options(RSiena.threads = k)`)

Goal: use several cores in one R process without a cluster. Phases 1 and 3
simulate independent iterations. Phase 2 runs one simulation per step, but its
periods and groups are independent. Default `k = 1` keeps the old code path
and the old random numbers exactly.

### 9.1 Thread-local random streams (`src/utils/Random.h:31`, `src/utils/Random.cpp:24-105`)
R's generator (`unif_rand`, `rexp`, ...) is not thread-safe.
`ThreadRandomStream` is a xoshiro256++ generator seeded through splitmix64.
Creating one on a thread installs it in a `thread_local` pointer
(`Random.cpp:30`), and the destructor removes it again.
`nextDouble`, `nextInt`, `nextExponential`, `nextGamma` and `nextNormal`
(`Random.cpp:107-190`) draw from the stream when one is installed. Otherwise
they call R as before, so serial results are unchanged.
- Uniform draws are `((x>>11)+0.5)*2^-53`, strictly in (0,1).
- Exponential draws are `-log(u)/lambda`.
- Gamma and normal draws use the `<random>` distributions.
`nextInt` now goes through `nextDouble` (the same value as `n*unif_rand()` on
the R path).

### 9.2 Shared state made thread-safe
- `LogTable` / `SqrtTable` (`LogTable.cpp:34-60`, `SqrtTable.cpp:35-58`):
  - Previously they were created lazily (`if (!lpInstance) lpInstance = new ...`)
    and filled on demand, so two threads could race.
  - Now they use a C++11 function-local static, which is constructed exactly
    once, and the table is filled in the constructor. Lookups only read it.
    The values are the same `std::log` / `std::sqrt`.
- `Rf_error` -> `throw std::runtime_error` with the same message:
  - `NetworkVariable.cpp` (10 sites), `BehaviorVariable.cpp` (3),
    `Model.cpp` (2), `SdeSimulation.cpp` (1), `PrimaryLayer.cpp` (3) and
    `ml/Chain.cpp` (2).
  - `Rf_error` longjmps, which must never happen on a worker thread.
  - On R's thread, `SafeCall` (step 1.1) turns the exception into the same R
    error as before.
- Audit, checked and nothing to change:
  - Effects, caches and variables belong to their `EpochSimulation`.
  - `Data`, `EffectInfo` and `Model` are only read during a forward
    simulation: the flags and parameters are set before the threads start.
  - No `unif_rand` / `R_CheckUserInterrupt` calls remain outside `Random.cpp`.
- The remaining `Rprintf` calls are NaN diagnostics just before a throw.
- The profiling build's `SIENA_PROFILE_SCOPE` is not thread-safe. Profile with
  threads = 1.

### 9.3 `getStatistics` split into parse + compute (`siena07internals.cpp:1724-2100`, `siena07internals.h:238`)
`getStatistics` read the R effects list (`VECTOR_ELT`, `CHAR`, `PROTECT`) on
every call, for every period. That is not allowed from a worker thread. It is
now split into two functions:
- `parseStatisticSpecs` runs once on R's thread. It turns each effect row into
  a `StatisticSpec`: the kind (basic, structural, diffusion or covariate rate;
  eval, endow, creation, gmm), the names, the group and period, and the
  `EffectInfo*`.
- `computeStatistics` is pure C++ and has the same branches in the same order.
  The errors are now throws.

`getStatistics` is now a wrapper around the two (still used by
`siena07setup.cpp`). The serial `forwardModel` parses once per call
(`siena07models.cpp:134`) instead of once per period (`:369`).

### 9.4 `forwardModelThreaded` (`siena07models.cpp:499-706`, registered in `init.cpp`)
Runs NSIMS forward simulations. Every (simulation, group, period) is one task:
- **Seeds:** each task gets a 64-bit seed drawn from R's RNG on R's thread
  (two `unif_rand` calls), before any thread starts.
- **Workers:** THREADS-1 `std::thread`s plus the calling thread take tasks from
  an atomic counter. Each worker keeps one `EpochSimulation` per group and
  reuses it, as `forwardModel` does across periods.
- **Per task:** the worker reseeds its stream, then calls `runEpoch`, builds
  `State` and `StatisticCalculator`, and calls `computeStatistics`. It writes
  into its own column of preallocated `fra`/`scores`/`ntim` arrays.
- **Errors:** the first exception is kept and rethrown on R's thread after all
  threads are joined.

The results depend only on R's seed: not on the number of threads, nor on
which thread runs which task. This is checked in 9.6.

The seeds and the column layout match `forwardModel`, minus the options it
does not support: finite differences, stored seeds, `randomseed2`, chains,
likelihoods, actor statistics, change contributions, `returnDeps`.

### 9.5 R side (`R/simstatsc.r:82-90, 190-237`, `R/phase3.r:652-666, 782-796`)
- `sienaThreads()` reads `getOption("RSiena.threads", 1)`.
- `simstatsThreadable()` returns FALSE for any of the unsupported options, or
  on a cluster (`z$cl`).
- `simstats0c` uses the threaded path with `nsims = 1` when threads > 1 (phase
  2, and any other caller). The periods and groups of one simulation then run
  in parallel.
- `doPhase1or3Iterations` (phases 1 and 3, without a cluster) fills a buffer
  with `simstats0cThreaded(..., nsims = 8*threads)` and takes one result per
  iteration (as the step 2 chunks do). Stores, displays and the order of
  iterations are unchanged.
  - Not used with `maxlike`, `thetaFromFile`, `lrt` or finite differences.
  - `x$threadBatchSize` overrides the batch size.

### 9.6 Verification
- `threads = 1` (default): `dev_step9_serial.rds`. 9 runs IDENTICAL, ex4 CLOSE
  (3e-13).
- `dev/verify/run_examples.R` now sets `R_LIBS`, so that the PSOCK workers of
  x8/x9 load the RSiena build under test. Before, they silently loaded the
  installed one. That only came to light because the dev build has new R
  functions.
- `dev/verify/threads_check.R` (n3 = 1000; serial2 = serial with another seed,
  for calibration). Max |Δθ|/se vs serial with the same seed:

| model | serial2 (other seed) | threads 2 | threads 8 | 2 vs 8 |
|---|---|---|---|---|
| s50 network + behaviour (16 par.) | 0.18 | 0.09 | 0.09 | identical |
| s50 conditional | 0.29 | 0.36 | 0.36 | identical |
| two groups | 0.14 | 0.13 | 0.13 | identical |

  The threaded estimates differ from serial by about as much as a change of
  seed does. Absolute differences are up to about 0.1 at n3=1000; that is
  Monte Carlo error, not a bias. `bench_large` with n3=200: threads 2/4/8/16
  are identical to each other, max |Δθ|/se 0.32 vs serial.

### 9.7 Timings (normal build; the other R job with about 40 processes was running)

| run | serial | 2 threads | 4 threads | 8 threads | 16 threads |
|---|---|---|---|---|---|
| bench_large (n3=200) | 13.13 s | 5.50 s | 4.28 s | 3.62 s | 3.49 s |
| s50 network + behaviour (n3=1000) | 5.02 s | 2.86 s | | 2.21 s | |
| s50 conditional (n3=1000) | 1.69 s | 1.16 s | | 0.67 s | |
| two groups (n3=1000) | 4.46 s | 2.73 s | | 1.49 s | |

Phase 2 can use at most groups × periods threads (2 for 3-wave data). So it
limits the speedup for few-wave data, while phases 1 and 3 scale with
threads. (The serial bench_large was 9.96 s in step 8 on a less busy
machine.)

---

## Step 10 — `nbrNodes` runs in threads; phase 2 averaging that converges

**Question asked:** why did `nbrNodes > 1` not use threads, and could phase 2
average several simulations per step, for precision and speed?

Phase 2 already had that averaging, but only with a PSOCK cluster
(`z$int = nbrNodes`): each step averaged the deviations of `nbrNodes`
simulations (`phase2.r`, `rowMeans(fra)`). Step 10 keeps that algorithm, runs
it in threads of the R process, and fixes how it scales with the number of
nodes.

### 10.1 `nbrNodes` as threads (`R/robmon.r:71-86, 446-457`)
* `nbrNodes >= 2` without a cluster given in `cl` now runs the `nbrNodes`
  simulations of each iteration with `forwardModelThreaded`. No PSOCK
  processes are started, so there is no copying of data and model to workers
  and no start-up cost. `z$nodeThreads = max(nbrNodes, getOption("RSiena.threads"))`.
* `sienaNodesAsThreads(z, x)` decides this. It requires `simstats0c` (method
  of moments), no maximum likelihood, no finite differences, no chains,
  change contributions or `phase2imp`. Otherwise the PSOCK cluster is used
  as before. `options(RSiena.nodeThreads = FALSE)` forces PSOCK.
* The results do not depend on the number of threads (only on the seed and
  `nbrNodes`).
* `siena07.r:263, 541`: `.Random.seed` is only restored if a cluster saved it.

### 10.2 One dispatcher for the node simulations (`R/simstatsc.r:250-276`)
* `simstatsNodes(z, zsmall, xsmall, nsims)` returns the `z$int` simulations
  of an iteration. It uses `clusterCall` on a cluster. With threads it uses
  `forwardModelThreaded`; when that cannot be used (finite differences), it
  runs the simulations one after another.
* Callers:
  * `phase2.r:322` (the averaged step);
  * `phase3.r:824-857` (phases 1 and 3). With threads, phase 1 is chunked
    too: one call makes the simulations of about `8 * threads / nbrNodes`
    iterations, consumed `nbrNodes` at a time (`phase3.r:646-655`).
* **Finite differences that switch on during phase 1** (unreliable
  derivatives, symmetric networks) keep working with threads:
  * the base simulations run serially and keep their seeds
    (`z$nodeSeeds`, `phase3.r:852`);
  * `FiniteDifferences` restores each simulation's seeds before its
    perturbed runs (`phase1.r:522-534`), as each PSOCK worker did.
  * Phase 2 needs no seeds and always uses threads (`simstatsc.r:259`).

### 10.3 Phase 2 scaling with several simulations per step (`R/siena07.r:155-158, 395-398, 644-652, 965-985`)
**Bug found.** The old cluster rule multiplied the initial gain by
√nbrNodes and divided the minimum subphase lengths by nbrNodes. With 16 nodes
(gain 0.8, about 12 steps in subphase 1) it **did not converge**. On the s50
model, PSOCK and threads alike gave `tconv.max` 0.8–1.8 on all 4 seeds,
with |Δθ|/se 0.35–0.69 against a long serial run (`dev/verify/nodes_many.R`).

Averaging m simulations reduces the noise of a step by a factor m. It does
not speed up the deterministic progress, which goes with gain × number of
steps. Experiments (s50, 4 seeds, m = 2–24) showed:

| rule (gain ×, lengths ÷) | m=16 tconv.max | note |
|---|---|---|
| √m, m (old) | 0.84–1.85 | not converged |
| √m, √m | 0.91–1.46 | not converged: gain too large |
| m^¼, √m | 0.09–0.25 | converges |
| 1, √m | 0.10–0.16 | converges; large model worse (too few steps) |
| 1, 1 | 0.11–0.16 | converges; most simulations |
| **g = min(√m, 2), g** | 0.10–0.15 | converges; chosen |

**New rule (`nodeScaling`):**
* g = min(√nbrNodes, 2);
* the gain is multiplied by g;
* the minimum subphase lengths, and the 200 extra iterations allowed
  (`n2maximum`), are divided by g.
* So gain × steps is the same as with one simulation per step, and the
  noise per step is no larger (g²/m ≤ 1).
* The cap on the gain (0.4 for the default `firstg` 0.2) keeps it stable for
  any number of nodes.
* `options(RSiena.nodeScaling = "legacy")` restores the old rule (used to
  check that the PSOCK path still reproduces the baseline).

This changes results with `nbrNodes >= 2` also for PSOCK clusters, within
Monte Carlo error.

### 10.4 Returned dependent variables from threads (`src/siena07models.cpp:76-160, 614-626, 763, 813-845`; `R/simstatsc.r:195-248`)
* `forwardModelThreaded` has a new argument `RETURNDEPS` (registered with 8
  arguments in `init.cpp:81`).
* Worker threads copy each simulated variable into plain C++ vectors
  (`SimulatedValues`, filled by `copySimulatedValues`):
  * networks as an edge list (ego, alter, value; 1-based);
  * behaviour and continuous variables as their values.
* After the threads have joined, the main thread builds the same R objects
  as `forwardModel` (`sims[[group]][[variable]][[period]]`).
* `nameSimulatedDeps` (factored out of `simstats0c`) names them for both
  paths.
* So `returnDeps = TRUE` (for `sienaGOF`) no longer turns threading off;
  `simstatsThreadable` no longer excludes it.

### 10.5 Harness
* `run_examples.R`: environment variables `RSIENA_NODETHREADS=false` and
  `RSIENA_NODESCALING=legacy` give the old PSOCK behaviour.
* New `dev/verify/nodes_check.R`: determinism, agreement, `returnDeps`
  structure and `sienaGOF`, forced finite differences, timings.
* New `dev/verify/nodes_many.R`: convergence over seeds and node counts.
* `bench_large.R`: arguments 5 (`nbrNodes`) and 6 (`none`: no `n2start`).

### 10.6 Verification
* Without `nbrNodes`: all runs IDENTICAL to the baseline, ex4 CLOSE (3e-13).
* PSOCK + legacy scaling: x8 and x9 IDENTICAL.
* Default (x8 threads, x9 PSOCK with the new scaling): max |Δθ| 0.09 and
  0.02, Monte Carlo error at n3=100–200.
* `nodes_check.R` (s50 network + behaviour, n3=1000):
  * nbrNodes = 4 in 4 and in 12 threads: identical.
  * max |Δθ|/se against serial, compared with 0.18 for serial with another
    seed:

    | run | max \|Δθ\|/se |
    |---|---|
    | threads 4 | 0.09 |
    | threads 8 | 0.10 |
    | PSOCK 4 | 0.15 |
    | threads 16 | 0.13 |
    | threads 24 | 0.13 |

  * `returnDeps`: same structure as serial. Mean simulated ties 115.8 vs
    115.8, mean drink 3.35 vs 3.31. `sienaGOF` works on the threaded
    simulations.
  * Finite differences forced through threads vs PSOCK: |Δθ|/se 0.11.
* `nodes_many.R`, new rule, 4 seeds each:

  | nbrNodes | tconv.max | max \|Δθ\|/se |
  |---|---|---|
  | 2 | 0.12–0.24 | ≤ 0.16 |
  | 4 | 0.14–0.36 | ≤ 0.15 |
  | 8 | 0.15–0.26 | ≤ 0.13 |
  | 16 | 0.10–0.15 | ≤ 0.12 |
  | 24 | 0.11–0.17 | ≤ 0.12 |

  Reference: a serial run with n3 = 4000.

### 10.7 Timings (machine otherwise idle; i7-14650HX, 8 P + 8 E cores, 24 threads)

| run | serial | `RSiena.threads=8` | nbrNodes 2 | 4 | 8 | 16 | PSOCK 4 | PSOCK 8 |
|---|---|---|---|---|---|---|---|---|
| s50 network + behaviour (default nsub, n3=1000) | 5.05 s | (2.2 s, step 9) | 3.17 s | 2.15 s | **1.99 s** | 4.32 s | 3.79 s | 4.19 s |
| bench_large (n=300, nsub=1, n3=400) | 13.72 s | 4.14 s | | 5.47 s | 4.81 s (3.98 s with 16 threads) | 6.33 s | | |

* nbrNodes 4–8 is the sweet spot on this machine. Above that, the extra
  phase 2 simulations cost more than the extra cores give: E-cores and
  hyperthreads, about 50% efficiency at 16 threads in
  `forwardModelThreaded`.
* Each threaded call has about 1–2 ms of fixed cost (starting threads, one
  `EpochSimulation` per thread). That matters only for very small models; a
  persistent thread pool could remove it.
* For a large model, `nbrNodes` buys precision (8× the phase 2 simulations)
  at about the speed of `RSiena.threads`. For pure speed with the serial
  algorithm, use `options(RSiena.threads = k)`.
---

## Experiment (no code change) — compiler flags and PGO

GCC 14.3 (Rtools45). The flags were set through `R_MAKEVARS_USER` for these
test builds only; the package's Makevars files are unchanged. Each build was
timed twice, serially, on an idle machine.

| build | bench_large (n3=200) | x6_s50_beh | x7_s50_ML |
|---|---|---|---|
| default (`-O2`) | 10.3–10.5 s | 3.70 s | 28.6 s |
| `-O3 -march=native` | 9.4–9.6 s | 3.45 s | 26.1 s |
| plus PGO (trained on `run_examples.R` and bench_large, n3=100) | 9.1–9.3 s | 3.27 s | 23.8 s |

- **Results:** x6 and x7 are IDENTICAL to the default build and ex4 is CLOSE,
  as before.
- **PGO:** build with `-fprofile-generate=DIR -fprofile-update=prefer-atomic`,
  then run the training workload, then rebuild with `-fprofile-use=DIR
  -fprofile-partial-training`.
- **Not for CRAN:** a CRAN binary cannot use `-march=native`. Both options
  only make sense for local builds.

**Profile (profiled build, bench_large).** Network effects take about half of
`tieFlipContributions`. The covariate effects `egoX`, `altX` and `simX` are
the largest share, and they still go through the per-alter virtual call path,
not the batched one (step 5).

**ML profile (x7).** `insertPermute` and `deletePermute` take 91 of 103 s,
mostly `NetworkVariable::probability` (17.1M calls). Each call recomputes the
ego's whole distribution.

---

## Step 11 — covariate effects: cached covariate access, inPopX/outActX family

Verified: `dev_step11.rds`, all 10 runs IDENTICAL to `dev_step10.rds`.
- **New `dev/verify/cov_effects_check.R`:** a MoM model and an ML model with
  every effect whose code changed. It covers:
  - a centered covariate with missing values;
  - an uncentered covariate, for the sqrt versions (`parameter = 2`);
  - a changing covariate;
  - a dependent behavior variable used as covariate.

  Run with the step 10 build and this build: theta, covtheta, sf and dfra
  are bit-identical.
- **bench_large:** new 7th argument `cov`, which adds `inPopX`, `outActX`,
  `egoXaltX` and `simRecipX` for x. Results are identical to step 10.
- **Threads:** with `RSiena.threads` 4 and 8 the results are identical, so they
  are still independent of the number of threads.

### Correction to the earlier analysis
`egoX`, `altX` and `simX` already used the batched contribution loop of step 5
(`SIENA_NETWORK_BATCH_CONTRIBUTIONS`). The cost was in what that loop calls
per alter:
- `CovariateDependentNetworkEffect::value()` and `actor_similarity()` were
  out-of-line;
- each call worked out again whether the covariate is constant, changing, a
  behavior or a continuous variable;
- each then made another out-of-line call: `ConstantCovariate::value`,
  `Covariate::similarity`, `BehaviorLongitudinalData::overallMean`, and so on.

### 11.1 Inline, cached covariate access
**Files.**
- `CovariateDependentNetworkEffect.h:113-175` (inline `value`, `missing`,
  `actor_similarity`) and `.cpp:143` (`cacheCovariate`, called at the end of
  both `initialize` overloads, lines 97 and 136).
- The same for the alter functions: `generic/CovariateNetworkAlterFunction.h:103-160`
  (`covvalue`, `missing`, `actor_similarity`) and `.cpp:122`.
- New accessors: `ConstantCovariate::values()` and `missings()`
  (`ConstantCovariate.h:33`), `ChangingCovariate::observationCount()`
  (`ChangingCovariate.h:37`).

**What `cacheCovariate` stores once per period:**
- a constant covariate: a pointer to its value and missing arrays;
- a changing covariate: copies of the values and missing flags for the period,
  but only if that observation exists, so nothing outside the data is read in
  advance; otherwise the old out-of-line call is kept (`changingValueUncached`);
- a behavior or continuous variable: the overall mean. The values themselves
  are still read through the state pointer, because they change during the
  simulation;
- the range and similarity mean of the covariate.

**Same results.** `actor_similarity` evaluates the same expression,
`1.0 - fabs(a - b) / range - similarityMean`, on the same values. Missing
values of a behavior or continuous variable use the old function
(`missingUncached`).

**Who benefits:**
- every subclass of `CovariateDependentNetworkEffect`: egoX, altX, simX, diffX,
  sameX, higher, egoXaltX, simRecipX, the thresholded and squared variants,
  and so on;
- every user of `CovariateNetworkAlterFunction`: the inPopX family and the
  distance-2 covariate functions.

### 11.2 inPopX, outPopX, inActX, outActX (`CovariateDegreeFunction`)
Profile (profiled build, bench_large with `cov`, n3 = 100): inPopX took 2.4 s
and outActX 1.9 s of the 10.5 s in `tieFlipContributions`. All other
covariate effects took at most 0.3 s each. For every alter, `value(alter)`
iterates over a set of ties and sums the covariate:
- `inActX` and `outActX` (`forEgo`) sum over the **ego's** ties. The result
  does not depend on the alter, yet it was computed n times per ministep.
- `inPopX` and `outPopX` sum over the **alter's** in- or out-ties, which is
  O(number of ties) per ministep, although one ministep changes at most one
  tie.

**Changes:**
- **Batched function values.** New virtual
  `AlterFunction::values(alters, count, out)` (`AlterFunction.cpp:69`); the
  default calls `value()` per alter. `GenericNetworkEffect` now overrides
  `calculateContributions` (`GenericNetworkEffect.cpp:146`) and calls it.
- **`CovariateDegreeFunction::values` (`.cpp:188`):**
  - For the ego versions, the ego's sum is computed once, on the first
    non-missing alter. Missing alters still get 0 when `excludeMissing` is set.
  - For the alter versions with a fixed covariate (constant or changing), it
    keeps the sum for every actor in `ltieSums` (`tieSum` at `.cpp:122`,
    `updateTieSums` at `.cpp:152`). The sums are refreshed as follows:
    - if the network's `modificationCount` is unchanged, all sums are reused;
    - if it went up by exactly one and that change was a single
      `changeTieValue`, only the sum of the actor whose ties changed is
      computed again: the receiver for in-ties, the sender for out-ties;
    - otherwise, all sums are computed again. This happens at the start of a
      period, and in ML after `resetVariables`.

    A sum is always computed in full, over the same ties in the same order, so
    the values are bit-identical. The sqrt and its check for negative values
    are applied per alter, as before.
  - With a behavior variable as covariate, the values change during the
    simulation, so the old per-alter path is kept.
- **Network change tracking.** `Network` now records the tie changed by the
  last `changeTieValue` (`lastChangeSender/Receiver`, `Network.h:97`, set at
  `Network.cpp:275`). Assignment (`:137`) and `clear()` (`:349`) set them to
  -1. These are the only three places that increment `lmodificationCount`.

### Build note
`R CMD INSTALL` without `--preclean` does not recompile a `.cpp` file when
only a header it includes has changed. After changing a header, install with
`--preclean`.

### Timings (normal build, same machine, idle)

| run | step 10 | step 11 |
|---|---|---|
| bench_large (n3=200) | 10.33 s | 9.58–9.67 s |
| bench_large + `cov` effects (n3=200) | 19.73–19.91 s | **11.50–11.63 s** (−41%) |
| `cov_effects_check.R` (s50, MoM + ML) | 29.4 s | **16.1 s** (−45%) |
| x6_s50_beh | 3.64 s | 3.47–3.55 s |

---

## Step 12 — batched contributions for many more effects

A survey of all effect classes looked for two kinds of per-alter work that
could be shared:
1. Work that does not depend on the alter but was repeated for every alter.
2. Loops over the ego's ties with a test of a tie to each alter.

This step fixes the cases found. Every change gives **identical results**:
- Integer counts are the same whatever the order.
- The two sums of doubles (`transTripX`, `simXTransTrip`, `toU`) start from
  each alter's initial value and add the same terms in the same order.

**Verification:**
- `dev_step12.rds`: all 10 runs IDENTICAL to step 10. `cov_effects_check.R`
  is IDENTICAL to the step 10 build.
- **New `dev/verify/effects_identity.R`:**
  - It simulates (simOnly, n3 = 60 or 300) five groups of models in which
    every changed effect has a nonzero parameter (±0.1). A parameter of 0
    would hide a wrong contribution.
  - The groups cover: a constant covariate with missing values, a changing
    covariate, a behavior variable as covariate, two networks, a dyadic
    covariate, and user-defined 2- and 3-way interactions.
  - `sf` and `ssc` are bit-identical between the step 10 build and this build.
- **ML:** a run with transTripX, altDist2, sameXTransTrip, altXOutAct,
  homXOutAct and simXTransTrip gives identical theta, covtheta and sf.
- **bench_large:** new 7th argument `tri`, which adds transTripX,
  simXTransTrip, altDist2, totDist2 and altXOutAct for x, and sameXTransTrip,
  homXOutAct and sameXOutAct for a new categorical covariate xc. Results are
  IDENTICAL. Threads 3 and 8 give identical results.

### 12.1 Distance-2 covariate functions (`CovariateDistance2NetworkFunction.cpp:162`)
**Problem.** `preprocessEgo` recomputed the total and average alter covariate
value for **all n actors** on every call, which is O(ties) per ministep.
**Fix.** Same scheme as `inPopX` (11.2):
- The arrays are kept for the network state (pointer and
  `modificationCount`).
- After a single tie change, only the sender (out-ties) or the receiver
  (in-ties) is computed again: `computeOutActor` and `computeInActor`
  (`:215`, `:257`) contain the old loop bodies.
- With a behavior variable as covariate, everything is recomputed as before.

**Effects:** altDist2, totDist2, altInDist2, totInDist2, simDist2,
simEgoDist2, simEgoInDist2, and the W variants.

### 12.2 Effects whose ego part was recomputed per alter
**Change.** Each class now has a `calculateContributions` override that runs
the loop over the ego's ties once per ministep. The alter terms are applied
per alter exactly as before. None of these classes has subclasses.

**Classes and effects:**
- `AlterCovariateActivityEffect.cpp:89` (altXOutAct): the sum of v_h over the
  ego's out-ties, added in the same order.
- `SameCovariateActivityEffect.cpp:188` (sameXOutAct, diffXOutAct,
  sameXReciAct, diffXReciAct): the count of qualifying out-ties.
- `CrossCovariateActivityEffect.cpp:210` (crossXOutAct): degsame and degdiff.
- `TruncatedOutXEffect.cpp:117` (outXMore): the truncated count.
- `HomCovariateActivityEffect.cpp:135` (homXOutAct): here the comparison does
  involve the alter's value.
  - The count over all out-ties is computed once for each distinct alter
    value, using the same comparison.
  - The alter itself is subtracted when it is an out-neighbour that satisfies
    the comparison.
  - With more than 32 distinct values, it falls back to the per-alter code.
- `AverageDegreeEffect.cpp:91` (avDeg): the total out-degree is summed once
  instead of once per alter, an O(n) loop. The arithmetic is unchanged,
  including the integer `2/n` (see the avDeg note below).

**Generic functions** (new `values()` overrides) whose value does not depend on
the alter:
- `DegreeFunction.cpp:51` (avDegIntn);
- `DegreeDistance2Function.cpp:138` (dist2OutInActIntn);
- `OutActDistance2Function.cpp:139` (outOutActIntn, outOutAvIntn).

`DoubleOutActFunction.cpp:123` (doubleOutAct) counts the common out-neighbours
once.

### 12.3 Covariate triad effects: per-ministep tables
**Before.** These effects loop over the ego's out-ties h and test `tieValue`
(a map lookup) between h and each alter: O(deg(ego) · n · log) per ministep.

**After.** One pass over the ego's out-ties h. For each qualifying h, the
in-ties or out-ties of h add to a per-actor work array. The work arrays are
mutable members, so each simulation has its own.

**Effects:**
- `CovariateTransitiveTripletsEffect.cpp:88` (transTripX) and
  `SimilarityTransitiveTripletsEffect.cpp:93` (simXTransTrip): sums of
  doubles, each started from the alter's own initial term.
- `SameCovariateTransitiveTripletsEffect.cpp:115` (sameXTransTrip,
  diffXTransTrip).
- `SameCovariateTransitiveReciprocatedTripletsEffect.cpp:112`
  (sameXTransRecTrip, diffXTransRecTrip).
- `HomCovariateTransitiveTripletsEffect.cpp:149` (homXTransTrip,
  homXTransRecTrip).
- `JumpCovariateTransitiveTripletsEffect.cpp:134` (jumpXTransTrip).

**Generic two-network functions** (`values()`):
- `SameCovariateInStarFunction.cpp:95` and `SameCovariateOutStarFunction.cpp:96`
  (homCovNetNet, jumpFrom, jumpSharedIn, homCovNetNetIn);
- `SameCovariateTwoPathFunction.cpp:113` (sameWWClosure, diffWWClosure,
  jumpWWClosure);
- `DifferentCovariateInStarFunction.cpp:101` and
  `DifferentCovariateOutStarFunction.cpp:101` (contrastCovNetNet,
  allDifCovNetNet, and their In variants);
- `SameCovariateMixedTwoPathFunction.cpp:114` (sameWXClosure, diffWXClosure,
  homWXClosure, jumpWXClosure, sameXWClosure, diffXWClosure);
- `WeightedMixedTwoPathFunction.cpp:90` (toU).

The DifferentCovariate*Star functions use the batched path only when
`lnotBothDifferent` is set, because otherwise the condition involves the alter.

**Not changed:** `MixedOnlyTwoPathEffect` (toAny). Its "no other common
neighbour" logic has early exits that do not fit a single pass.

### 12.4 Batching passed through composite effects
- `ConditionalFunction::values` (`ConditionalFunction.cpp:123`) evaluates the
  predicate per alter, then gives the if- and else-functions their alters as
  one batch each. Many functions in 12.3 are used inside a
  `ConditionalFunction`.
- `NetworkInteractionEffect::calculateContributions`
  (`NetworkInteractionEffect.cpp:111`): before, user-defined interactions
  called each component per alter, so their components never used a batched
  path. Now each component computes its contributions as one batch, and the
  results are multiplied in the same order (c1 * c2, then *= c3).

### Pre-existing issues found (fixed in Step 13, which see)
- **avDeg** (`AverageDegreeEffect::calculateContribution`).
  - **The statistic:** s_i = x_i+ (x_++ / n - c).
  - **The exact change statistic** (with the tie minus without it) is
    (x_++ + x_i+ + 1)/n - c without a tie to the alter, and
    (x_++ + x_i+ - 1)/n - c with one. Here x_++ and x_i+ are the current
    totals.
  - **What the code computes:** (x_++ + x_i+)/n - c ± `2/n`, so the intended
    term is ±2/n, where ±1/n would be correct.
  - **And in fact:** `2/this->pNetwork()->n()` is integer division, so the term
    is 0 for n > 2. The code therefore uses the midpoint, (x_++ + x_i+)/n - c,
    which differs from the exact value by 1/n.
- **sameXTransTrip and family:** `inequalityCondition(int a)` takes an `int`,
  so the covariate difference is truncated toward zero before it is compared
  with EPSILON. For a covariate with non-integer differences (after
  centering, or a continuous covariate), any |difference| < 1 counts as
  "same".

### Timings (normal build, same machine, idle)

| run | step 10 | step 12 |
|---|---|---|
| bench_large + `tri` effects (n = 300, n3 = 200) | 74.99 s | **15.79 s** (4.7×) |
| ML, s50 with 6 of these effects | 58.5 s | **18.7 s** (3.1×) |
| `effects_identity.R`, n3 = 300 (s50, 5 groups) | 17.8 s | 8.8 s |
| — triad effects, constant covariate | 4.13 s | 1.73 s |
| — distance-2 effects | 4.00 s | 2.16 s |
| — two-network effects | 4.41 s | 2.11 s |
| bench_large (standard effects) | 10.33 s | 9.67 s |

---

## Step 13 — two bug fixes that change results (avDeg, sameXTransTrip family)

Both were found in Step 12 (see "Pre-existing issues found" there). Unlike
all earlier steps, these **deliberately change results** for models that use
these effects. Models that do not use them are not affected: all 10
`run_examples.R` runs are IDENTICAL to Step 12, and so are 4 of the 5
`effects_identity.R` groups.

### 13.1 avDeg (average degree): wrong change statistic in the simulation

**Files:** `src/model/effects/AverageDegreeEffect.cpp:57-75`
(`calculateContribution`) and `:95-122` (batched `calculateContributions`).

**What was wrong.** The effect's statistic is s_i = x_i+ (x_++/n - c), with
x_i+ the out-degree of i, x_++ the total number of ties and c the centering
constant. In the simulation, the probability of a tie change uses the change
statistic: s_i with the tie i→j minus s_i without it. Writing T = x_++ and
d = x_i+ for the network without the tie, this is
(d+1)((T+1)/n - c) - d(T/n - c) = (T + d + 1)/n - c.
Expressed in the current network: (x_++ + x_i+ + 1)/n - c when there is no
tie to j, and (x_++ + x_i+ - 1)/n - c when there is one.

The old code computed (x_++ + x_i+)/n - c and then added or subtracted
`2/this->pNetwork()->n()`. Two errors:
- the intended correction ±2/n should have been ±1/n;
- `2/n()` divides two integers, so it is 0 for every n > 2, and the
  correction was not applied at all.

So the simulation used the midpoint (x_++ + x_i+)/n - c, which is off by
1/n for every tie change. The statistic itself (`egoStatistic`, used for the
targets and the simulated statistics) was correct, so the model simulated
and the statistic being fitted did not quite match.

**The fix.** The sum T + d ± 1 is formed in a double and divided by n once:
`(total + outDegree(ego) ± 1)/n - lcentering`. The batched version does the
same per alter.

**Effect on results.** The targets do not change; the estimates do. On s50
(3 waves, density + reciprocity + avDeg, n3 = 200, seed 11):

| | old | new | se (new) |
|---|---|---|---|
| target avDeg | 90.80 | 90.80 | |
| outdegree (density) | -1.749 | -1.611 | 1.06 |
| reciprocity | 2.861 | 2.861 | 0.19 |
| average degree | -1.613 | -1.935 | 2.73 |

The change is well within one standard error here (with n = 50 the error was
1/50 per tie change), but it is systematic, not Monte Carlo noise. It matters
more for small networks.

### 13.2 sameXTransTrip, diffXTransTrip, sameXTransRecTrip, diffXTransRecTrip: covariate difference truncated to an integer

**Files:** `src/model/effects/SameCovariateTransitiveTripletsEffect.h:35`,
`.cpp:41-50`; `src/model/effects/SameCovariateTransitiveReciprocatedTripletsEffect.h:37`,
`.cpp:38-47`. (These two classes implement the four effects:
`EffectFactory.cpp:781-795`, with `same = true` for sameX…, `false` for
diffX….)

**What was wrong.** "Same" is decided by
`inequalityCondition(value(h) - value(ego))`, which tests
|difference| < EPSILON (same) or ≥ EPSILON (different). The function took an
`int` argument, so the covariate difference was truncated toward zero first.
For a covariate whose values are not all integers, any two actors with
|difference| < 1 counted as "same": e.g. 2.3 and 3.1 were "same", while
2.9 and 4.0 were not. Both the statistic and the contributions used the
same function, so the model was consistent, but it did not mean what the
effect name and the manual say.

**The fix.** The argument is now `double`, and `abs` is replaced by `fabs`
(with `#include <cmath>`), so the comparison is on the exact difference.

**Effect on results.** None for covariates with integer values (the
difference is an integer, so truncation did nothing). Centering does not
matter, since it cancels in the difference. This covers most uses (the
effects are meant for categorical covariates). For non-integer covariates
the statistic changes. On s50 with z = (alcohol + uniform(-0.45, 0.45)),
rounded to 2 decimals (3 waves, n3 = 200, seed 11):

| effect | target old | target new | theta old (se) | theta new (se) |
|---|---|---|---|---|
| transitive triplets same z | 120 | 4 | 1.352 (0.37) | 0.973 (0.76) |
| transitive triplets diff. z | 105 | 221 | 0.828 (0.27) | 1.152 (0.21) |
| trans. rec. triads same z | 85 | 3 | -1.319 (0.59) | -1.314 (1.13) |
| trans. rec. triads diff. z | 90 | 172 | -0.178 (0.47) | -0.891 (0.31) |

With the integer covariate (alcohol itself) all targets, estimates and
standard errors are IDENTICAL to the old code.

### Verification
- `run_examples.R` → `dev/verify/dev_step13.rds`: all 10 runs IDENTICAL to
  `dev_step12.rds` (none uses these effects).
- `effects_identity.R`: groups triads_sm_beh (sameXTransTrip with integer
  covariates), dist2, twonet and interactions IDENTICAL to step 10. Group
  triads_x differs, because it contains avDeg, whose contributions changed,
  so the whole simulated trajectory differs.
- The tables above: old = `lib_step10` build, new = this build.

---

## Step 14 — checking all effects (development tool; findings, nothing fixed yet)

### 14.1 The checker
**Files:** `src/siena07models.cpp:1296` (`checkEffectContributions`, a new
`.Call` entry point registered in `src/init.cpp`; declared in
`src/siena07models.h`) and `dev/verify/effects_check.R` (the driver).
Not used by any estimation code.

`effects_check.R` takes a rich data set: s50 friendship `fr`, a second
network `w2`, the behaviors `drink` and `smoke`, the covariates `x`
(centered), `xu` (non-centered), `z` (non-integer), `sm` (changing) and
two dyadic covariates. It includes every evaluation effect available for
`fr` and `drink` (1313 effects; w2 and smoke only appear as interaction
variables, since their own effects are the same) in chunks of 25. In each
siena07 run (simOnly), a `trace` on `terminateFRAN` calls the checker
while the C++ data and model still exist. The checker:
- takes the state at the start of period 1;
- changes it at random: 200 tie toggles per network, and 30% of the
  behavior values redrawn;
- checks 12 egos per effect, each against all alters.

It reports, per effect:
- **batch:** `calculateContributions` (batched) must equal
  `calculateContribution` exactly;
- **(A) toggle invariance:** the contribution of tie i→j must be the same
  with and without that tie (behavior: c(z, +1) = −c(z+1, −1));
- **(B) path independence:** with D(x, j) the signed change for toggling
  i→j, D(x, j) + D(x^j, k) = D(x, k) + D(x^k, j).
  If (A) or (B) fails, the contributions are not the changes of any
  function s_i(x).
- **stat:** the contribution must equal s_i(with) − s_i(without) for the
  effect's own actor statistic (`egoStatistic`). This statistic may
  legitimately differ (it is only the MoM target), so a mismatch here is
  informational.

Run time: about 4 minutes.

### 14.2 Results (1306 effects checked; 15 could not run)
- **Batched contributions:** 0 mismatches. All batched code of Steps 5–12
  equals the single-alter code bit for bit, for every effect.
- **(A)/(B) hold, but the actor statistic differs** (37 effects). These are
  by design: the target statistic counts each configuration once, or only
  in a related way. Examples: cycle3 (ratio 3), cycle4 and sharedPop
  (ratio 2), sameXCycle4, in2Plus/in3Plus/antiInIso2, sameXOutAct,
  transRecTrip2, transTrip.FR/FE, cl.XWX, XXW. The estimates are not
  affected.
- **(A) or (B) fails** (208 effects). Triage:
  1. **Documented elementary effects** (the manual: "not an evaluation
     effect", distinguishable only by ML). They are correct as designed:
     transTrip1/2, transTrip.EE, XWX1/2, cl.XWX1/2, XWX.ER, gwespFF/FB/RR,
     the `_ego` effects (outAct_ego, outActMore_ego, outActSqrtMore_ego,
     divOut_ego, reciAct_ego), inPop_dya, Jin, Jout.
  2. **Settings-model effects** (primary, primDegAct*, nonPCompress,
     primCompress). Their contributions depend on the setting step, so the
     check does not apply.
  3. **Generic alter-function effects whose contribution is evaluated in
     the current state**, so it is only approximately the change of the
     documented s_i:
     - inPopX (off by v_i, depending on whether the tie exists);
     - outActX (contribution W_i = Σ_h x_ih v_h, whereas the documented s_i
       = x_i+ W_i changes by W_i + (x_i+ + 1) v_j);
     - reciPop, reciPopSqrt, simDist2, sameXReciAct, diffXReciAct,
       homXTransRecTrip, toAny, homXOutAct2.
     Also effects that use only part of the change, as transTrip1 does:
     simXTransTrip, crossXOutAct, sameXTransRecTrip, diffXTransRecTrip,
     sameXWClosure, diffXWClosure, from.w.ind.
     This is how these effects are built (`GenericNetworkEffect`,
     `AlterFunction`). Whether the manual's s_i or the code is meant is a
     question for the maintainers. Not changed.
  4. **Behavior approximations** (small): quad_cc, avAlt_cc, totAlt_cc,
     indegAvGroup, indegTotGroup. They ignore that the contemporaneous mean
     or group values change with z_i. `constant`: the contribution is −1
     for any change, while the statistic is −|z_i − z_i(start)|. This is a
     proxy statistic, by design.
  5. **Clear bugs** (pre-existing in 2c36ea4; not changed, because results
     would change):
     - **totSim, totSimPopAlt** (`SimilarityEffect.cpp:156-162`): the change
       contribution subtracts `outDegree(actor) * similarityMean()`. That
       centering constant does not depend on z_i, so it cancels in
       s_i(z_i + d) − s_i(z_i). With it, both up and down steps get an extra
       −x_i+ · mean-similarity: an unintended degree-weighted penalty on any
       change. avSim (the average version) is correct.
       *Fix:* remove lines 158-161.
     - **avSimPopAlt, totSimPopAlt** (`NetworkDependentBehaviorEffect.cpp:384-388`,
       noted in Step 7): for alters with the same value as ego, the in-degree
       is added to `lnumberAlterHigherPop` instead of
       `lnumberAlterEqualPop`. *Fix:* use `lnumberAlterEqualPop`.
     - **avAltPop, totAltPop** (`AverageAlterEffect.cpp`, popularity branch
       of `calculateChangeContribution`): the contribution starts at
       `totalAlterValue(actor)` and is never multiplied by `difference`.
       So a step down gets the same sign as a step up, and an extra term is
       added. The checker shows the ratio contribution / change ≈ −1.1.
       *Fix:* start at 0, sum v_j x_+j, multiply by `difference`.
     - **avXAltDist2 family** (8 effects: av/tot × X/TX/AX × out/in,
       `AltersDist2CovariateAverageEffect.cpp:69-73` and the in-version):
       to exclude ego from alter j's covariate total, the code subtracts
       ego's **behavior** value (`centeredValue(actor)`) instead of ego's
       **covariate** value. *Fix:* `covariateValue(actor)`. (Identical
       only when the covariate is the behavior itself.)
     - **SettingSizeEffect** (`SettingSizeEffect.cpp:119`, found by a static
       scan): `statistic = 1/(size+1)` with `int size` is integer
       division, so the statistic of the inverse version is always 0.
       Settings model only.
- **Not run** (15): outXMore (needs parameter ≥ 1), homXOutAct2 (needs a
  non-negative categorical covariate), avAlt.2M.tie (parameter 1 or 2), and
  avGroupEgoX/totGroupEgoX (need a different data layout). These are
  limits of the driver, not of the effects.

---

## Step 15 — ML: incremental `setStateBefore`; contiguous tie-flip logits (all bit-identical)

### 15.0 New reference settings (`dev/verify/run_examples.R`)
At the user's request the reference models now run longer, so that results
that differ only by random numbers (Steps 16 and 17) agree more closely:
`nsub = 4, n3 = 1000, n2start = 100` for all runs. Exceptions: x7 (ML) uses
n3 = 500, and x9 (finite differences) uses `nsub = 3, n3 = 300`. The new
references are `dev/verify/baseline_v2.rds` (unmodified package) and
`dev/verify/dev_step14_v2.rds` (Step 14). Baseline vs Step 14 with the new
settings: 8 IDENTICAL, ex4 CLOSE (2e-13). x8 and x9 differ because nbrNodes
has run as threads since Step 10 (other random numbers): theta differs by up
to 0.014 (x8) and 0.068 (x9, finite differences, n3 = 300).
`run_examples.R` also takes `RSIENA_THREADS=k` (sets
`options(RSiena.threads = k)`).

`dev/verify/ml_check.R <lib> <out.rds> [n3]` (new) estimates three ML models
and saves theta, se, covtheta and sf:
- `net`: s50, 2 waves, transTrip + inPop;
- `missing`: 60 missing tie values, 3 waves;
- `netbeh`: network + drink behavior.

It also takes `RSIENA_THREADS`.

### 15.1 Incremental `setStateBefore` (item 1 of the optimization list)
`MLSimulation::setStateBefore(A)` must put the variables in the state just
before ministep A. It did this by resetting them to the start of the period
and replaying every ministep from the start of the chain up to A: O(chain
length) per Metropolis–Hastings proposal. Consecutive proposals usually look
at nearby positions, and most proposals are rejected, so the work is mostly
the same replay again.

Now the simulation remembers the state it left: "after ministep B (the base),
plus a log of the changes made since". A later call moves from B to A, forward
(execute B->next .. A->previous) or backward (undo B .. A), after undoing the
logged changes. It falls back to the full replay whenever it cannot prove that
the remembered state is valid.

- **Undo log** (`DependentVariable.h:64`, `:105-106`, `:221-222`): a
  `struct MLUndoRecord {variable, ego, alter, oldValue}` (alter = −1 for a
  behavior variable). While a log is attached, `NetworkChange::makeChange` and
  `BehaviorChange::makeChange` record what they change
  (`NetworkChange.cpp:72-76`, `BehaviorChange.cpp:67-71`). The new
  `MiniStep::undoChange` (`MiniStep.h:96`, empty in the base class) is
  implemented by `NetworkChange.cpp:87` (toggles the tie back, not on the
  diagonal) and `BehaviorChange.cpp:79` (value − difference).
- **Chain change tracking** (`Chain.h`, `Chain.cpp:54-60, 111, 139, 191-192,
  245-246, 621, 831-843`):
  - each chain gets a unique serial number (an atomic counter);
  - `lminChangedKey` is the smallest ordering key inserted or removed since
    `markStateBase()`. It is set to −∞ (meaning "anything may have changed")
    in the constructor, `clear`, `setupInitialState`, `changeInitialState` and
    `resetOrderingKeys`.
- **Change counts of behavior variables** (`BehaviorVariable.h`,
  `BehaviorVariable.cpp:161, 263, 286, 351`): `lmodificationCount` counts
  every write to the values. Networks already had a modification count.
- **`MLSimulation::setStateBefore`** (`MLSimulation.cpp:432-527`, helpers
  `:532-575`). The incremental path is taken only if all of these hold:
  - all variables are network or behavior variables (`MLSimulation.cpp:66-76`);
  - the remembered state is valid. `invalidateState()` is called by
    `initialize`, `connect`, `preburnin`, `runEpoch`, `initializeInitialState`
    and `resetVariables`;
  - it is the same chain (serial number);
  - no ministep at or before the base was inserted or removed since
    (`minChangedKey() > base key`);
  - every variable's modification count equals the remembered count plus its
    logged changes, so nothing changed the variables behind the log's back.

  Otherwise it does the full reset and replay, as before. Either way it then
  records the new base (`A->pPrevious()`), its key, the chain serial and the
  counts, clears and attaches the log, and marks the state valid.

**Why bit-identical:** the state reached is exactly the same integer tie and
behavior values (undo restores the old values recorded at the time), and the
random number stream is not touched.

**Gain:** the incremental path is used for 82% of the calls, at 9.5 µs
instead of 14.6 µs (profile of x7). That is about 3–4% of ML time, less than
first estimated: the MH proposals pick their positions at random, so the
distance between consecutive positions is often large.

### 15.2 Rates in ML (item 2): no change needed
The profile showed `calculateRates` at 4% of ML time. Most of that was the
profiler's own overhead (two scopes per call). `DependentVariable::calculateRates`
already caches the rates when they cannot change (`lvalidRates`,
`constantRates()`), so there was nothing to skip.

### 15.3 Contiguous logits in `calculateTieFlipContributions` (item 4)
`NetworkVariable.cpp:965-1105`, `NetworkVariable.h`
(`levaluationSigns`, `levaluationLogits`). The evaluation-effect loop added
`parameter * ±contribution` into `logits[alter]`. That is a scattered
read-modify-write through the alter index, with a branch on whether the tie
exists. Now pass 1 stores the sign (−1 for an existing tie, +1 otherwise) per
evaluation alter (`:1015`). The effect loop accumulates
`evalLogits[k] += parameter * (signs[k] * buffer[k])` over the contiguous k
(`:1068-1099`; when contributions are stored the same product is stored).
The result is copied to `logits[evaluationAlters[k]]` once at the end (`:1105`).
**Bit-identical:** the same products are added in the same order, and
`signs[k] * buffer[k]` is the exact negation or the value itself.

### 15.4 Verification
- run_examples (new settings): all 10 runs IDENTICAL to `dev_step14_v2.rds`.
  x7 (ML) 169.9 s → 156.7 s (−8%).
- `ml_check.R` (n3 = 200): net, missing, netbeh IDENTICAL to Step 14.
- `effects_identity.R`: all 5 groups IDENTICAL.
- bench_large (n = 300, n3 = 200): theta and se IDENTICAL; 9.55 s → 9.39 s.

---

## Step 16 — threaded forward simulation on by default

(Reverted by Step 19: without `nbrNodes` or `RSiena.threads` the simulation
is serial again.)

### 16.1 What changed (`R/simstatsc.r:82-90, 178-238`, `R/phase3.r:658-667`)
Step 9 made the threaded forward simulation an opt-in (`RSiena.threads > 1`).
It is now the default:
- `sienaThreads()` (`simstatsc.r:185`): without the option it returns
  `sienaDefaultThreads()`. Otherwise it returns the option's value, as
  before.
- `sienaDefaultThreads()` (`:216`): the number of physical cores
  (`parallel::detectCores(logical = FALSE)`), at most 8, computed once per
  session. Under `R CMD check` with `_R_CHECK_LIMIT_CORES_` set it is 2,
  following CRAN policy. The cap of 8: the Step 10 timings showed little gain
  beyond 8 threads on this machine (efficiency cores, hyperthreads).
- `sienaThreadedPath()` (`:206`): TRUE without the option, and for
  `RSiena.threads > 1`. It replaces the test `threads > 1` in `simstats0c`
  (`:86`) and `doPhase1or3Iterations` (`phase3.r:663`). So **the threaded
  path is used even on a one-core machine**: the results then depend only on
  the seed, not on the machine. Before, they would have changed with the
  number of cores.
- `options(RSiena.threads = 1)` gives the old serial simulation with R's
  random numbers, and so the old results exactly.
- man/siena.Rd (Details, "Threads"): documents the default, `RSiena.threads`, `RSiena.mlChains` (Step 17) and how to get the old
  results.

### 16.2 What it means for users
Estimates differ from those of the serial simulation within Monte Carlo
error, as any change of seed does (Step 9.6 measured this: the same size of
difference as a change of seed). A given seed gives the same results on every
machine and with any number of threads. Scripts that must reproduce results
from older versions set `options(RSiena.threads = 1)`.

### 16.3 Tests (`tests/newparallel.R`, `tests/newparallel.Rout.save`)
`newparallel.Rout.save` holds results of the serial simulation. The test now
sets `options(RSiena.threads = 1)` at the start (with a comment), so that its
output still matches. The same lines were added to the `.Rout.save` echo.

### 16.4 Verification
- `RSIENA_THREADS=1` (the old serial simulation): all 10 runs of
  run_examples IDENTICAL to `dev_step14_v2.rds` (this build also contains
  Step 17).
- Default (threads): against Step 14 (serial), with the new longer settings:

| run | max \|Δθ\|/se | se ratio default / serial | time serial → default |
|---|---|---|---|
| ex1, ex2 (conditional) | 0.007 | 1.06, 1.02 | 1.14 s → 0.97 s |
| ex3 (unconditional) | 0.043 | 0.97–1.10 | 1.05 s → 0.95 s |
| ex4 (continuous) | 0.076 | 0.65–1.19 | 5.94 s → 5.81 s |
| ex5 (ML, 4 actors) | 0 (theta from phase 2) | 1.02, 1.03 (rates NA in both) | 3.42 s → 3.14 s |
| x6 (s50 network + behavior) | 0.056 | 0.79–1.31 (most 0.93–1.07; the extremes are rates) | 9.61 s → 5.63 s |
| x7 (s50 ML) | 0 (theta from phase 2) | 0.66 (rate), 0.99–1.03 | 151.7 s → 134.3 s |
| x8, x9 (nbrNodes: already threads since Step 10) | IDENTICAL | 1.00 | |
| x10 (symmetric, type B) | 0.037 | 0.95, 0.98 | 7.24 s → 4.08 s |

  For calibration, x8/x9 between the baseline (PSOCK) and Step 14 (threads),
  which also differ only in their random numbers: max |Δθ|/se 0.034 and
  0.069, se ratios 0.81–1.20. Absolute theta differences are at most 0.028.
  The two timing columns were run at the same time on the same machine,
  which slows both. Small models are not slower with threads (ex1:
  one period, so no parallelism, and no extra cost).
- The ML rows (x5, x7) also contain Step 17: phase 3 with 8 chains (the
  rate se, see 17.4).

---

## Step 17 — ML phase 3: several independent chains, run in threads

(Step 18 replaced the fixed K = 8 by `nbrNodes`, and removed the option
`RSiena.mlChains`.)

### 17.1 The idea
In ML estimation, phase 3 estimates the covariance matrix: in every iteration,
each period's Markov chain (the sequence of ministeps between the
observations) is moved by `nrunMH` Metropolis–Hastings steps, and the scores
and derivatives of the resulting chain are recorded. Before, there was one
chain per period and the iterations were strictly sequential, one chain state
after the other (`mlPeriod`, one `.Call` per iteration and period). Now each
period has `K = 8` independent chains. Iteration b uses chain b mod K, and
the chains run in parallel threads. Every chain is a valid MCMC chain for the
same distribution, so the averages that phase 3 forms (mean score, mean
derivative, covariance of the scores) estimate the same quantities.
Consecutive iterations come from different chains, so they are almost
uncorrelated: lag-1 autocorrelation of the rate score about 0.05, against
about 0.4 with one chain.

All K chains start as copies of the chain at the end of phase 2, which is
already in equilibrium for theta; they diverge after the first MH run.

### 17.2 C++ (`src/siena07models.cpp:1148-1532`, `src/siena07internals.cpp:2215-2318`, `src/model/EpochSimulation.*`, `src/model/ml/MLSimulation.*`)
- **`mlChainsThreaded(DERIV, DATAPTR, MODELPTR, EFFECTSLIST, THETA,
  CALLGRID, NRUNMH, NSIMS, NCHAINS, THREADS, INIT, RETURNDEPS)`**
  (`siena07models.cpp:1172`, registered in `init.cpp`, declared in
  `siena07models.h`):
  - It runs NSIMS iterations for all periods (rows of CALLGRID). Each
    (period, chain) is one task, with its own random stream seeded from R's
    generator before the threads start. So the results depend on the seed, K
    and the batch size, **not on the number of threads**.
  - Per iteration it does exactly what `mlPeriod` does: a new `MLSimulation`
    on a copy of the chain, `runEpoch` (nrunMH MH steps), `updateProbabilities`
    with scores, `createInitialStateDifferences`, `createEndStateDifferences`.
    The resulting chain is the chain's next state. It records the scores,
    derivatives, accepts, rejects and aborts, and with RETURNDEPS the end state.
  - With INIT the K chains are copies of the last stored chain, which is
    removed. Otherwise they are the last K stored chains, left by the
    previous call. At the end the K chains are stored again, and the adapted
    permutation length (`currentPermutationLength`, per period on the Model)
    is set to the mean over the K chains.
  - Errors on a thread are kept and rethrown on R's thread after the join, as
    in `forwardModelThreaded`.
- **Shared Model flags made per simulation**
  (`EpochSimulation.h`, `EpochSimulation.cpp:1010-1036`):
  - `mlPeriod` switches `Model::needScores` / `needDerivatives` off for the MH
    steps and on for the final pass. With several simulations on one Model in
    parallel threads, that would race.
  - `EpochSimulation::needScores()` / `needDerivatives()` now return the
    simulation's own flags if `overrideModelFlags` was called, and the
    Model's otherwise.
  - All reads (`EpochSimulation.cpp`, `MLSimulation.cpp:231`,
    `DependentVariable.cpp:718`, `NetworkVariable.cpp:611-685, 974-975,
    2466-2484`, `BehaviorVariable.cpp:318-324, 769-774`) go through the
    simulation.
  - Unchanged for all existing code, which never overrides.
- **`MLSimulation::numberMLSteps(int)`** (`MLSimulation.h`,
  `MLSimulation.cpp:300`): nrunMH per simulation instead of the Model's (it
  differs by period).
- **`parseMLScoreSpecs` / `computeMLScores`** (`siena07internals.cpp:2219,
  2284`, `siena07internals.h`): `getScores` read the R effects list on every
  call, which a worker thread must not do. The list is now parsed once, on
  R's thread, into `MLScoreSpec`s in the same order. `computeMLScores` fills
  the same score and derivative vectors without R objects (as Step 9 did for
  `getStatistics`). `getScores` itself is unchanged and is still used by
  `mlPeriod`.
- Audit: the ML code (`src/model/ml`) has no `unif_rand`, `Rprintf` or
  `Rf_error` calls (only comments). All random draws go through `Random.cpp`,
  which uses the thread's stream. The incremental state of Step 15 is per
  simulation; the chain serial counter is atomic.

### 17.3 R (`R/maxlikec.r:167-229`, `R/phase3.r:670-682, 812-824`)
- (Removed in Step 18.) `sienaMLChains()` (`maxlikec.r:170`): `getOption("RSiena.mlChains", 8)`.
  It is deliberately not the number of threads, so that results do not depend
  on the machine. With 8 chains and fewer cores the work is the same; it is
  only less parallel.
- `maxlikecThreaded(z, nsims, nchains, init, threads)` (`maxlikec.r:180`)
  calls `mlChainsThreaded`. It returns a list of nsims results in exactly the
  form of `maxlikec` (fra with the sign change, `dff`/`dff2` through
  `reformatDerivs`, accepts/rejects/aborts summed over periods, sims, loglik).
- `doPhase1or3Iterations` (`phase3.r:670-682`) uses it in phase 3 when all
  of these hold:
  - `maxlike` and `sienaThreadedPath()`;
  - no cluster (`nbrNodes` processes);
  - no `thetaValues`, `lrt`, `returnChains` or `addChainToStore` (Bayes,
    importance sampling, `phase2imp`).

  Batches of `4 * K = 32` iterations (`x$mlBatchSize` overrides this); the
  last batch is cut to the iterations left. Results are consumed one per
  iteration, so all stores, displays and the order are as before.
- Phases 1 and 2 of ML are unchanged.

### 17.4 Verification
- **Serial unchanged:** with `RSiena.threads = 1`, `ml_check.R` (net,
  missing, netbeh) is IDENTICAL to Step 14 (so the flag refactoring changes
  nothing).
- **Thread count:** 2 and 8 threads give IDENTICAL theta, covtheta and sf for
  all three ML models.
- **Statistically the same:** s50 net (transTrip + inPop), n3 = 1000, seeds
  11–14:

| | se(rate) over 4 seeds | var(rate score) | lag-1 acf of rate score | time |
|---|---|---|---|---|
| serial (one chain, R RNG) | 0.75, 1.61, 0.79, 0.75 | 6.40–7.57 | 0.36–0.43 | 59 s |
| threaded, 1 chain | 0.78, 0.86, 0.91, 0.80 | 6.34–7.19 | 0.40–0.44 | 59 s |
| threaded, 8 chains | 0.74, 0.87, 0.82, 0.97 | 6.31–7.24 | 0.01–0.11 | 27 s |

  The standard errors of the other parameters agree to about 10% in all
  three variants. The rate's information is a small difference of two large
  numbers (mean derivative ≈ 8.2 minus score variance ≈ 6.8), so its se is
  very noisy in **every** variant: the serial run with seed 12 gave 1.61. An
  early comparison at n3 = 200 seemed to show larger se with threads; the
  seed study shows that this was this noise, not a bias.
- `returnDeps` with ML (2 periods, network + behavior): the sims have exactly
  the serial structure. For ML they are the end states of the chains, i.e.
  the observed data.
- Two groups (ML, `sienaGroupCreate`): runs; theta identical (it comes from
  phase 2); 28 s → 19 s.
- run_examples: see 16.4 (x5 and x7 are ML).
---

## Step 18 — ML chains from `nbrNodes`; ML probability of one alter; fewer copies in the statistics

(Step 19: the ML periods run in threads only with `nbrNodes` or
`RSiena.threads`, no longer by default.)

### 18.1 ML: number of phase 3 chains = `nbrNodes` (user's decision; results change within Monte Carlo error)
Step 17 fixed the number of phase 3 chains at 8 (`RSiena.mlChains`). At the
user's request it is now `nbrNodes`. That option is removed.
- **`R/robmon.r:91-104`, `sienaMLNodesAsThreads` (`:466`):** for maximum
  likelihood with `nbrNodes >= 2` (and `useCluster`, which `siena()` sets
  itself), no PSOCK processes are started:
  - `z$mlChains = nbrNodes` and `z$int2 = 1`. Before, the processes each took
    whole periods (`z$int2 = nbrNodes`, `clusterApply` by period in
    `maxlikec`), which needed `nbrNodes < number of periods`.
  - Not with `RSiena.threads = 1`, `RSiena.nodeThreads = FALSE`,
    `returnChains`, `phase2imp` or the chain store: then the PSOCK cluster
    by period is used as before (checked: runs with `nbrNodes = 2`,
    `RSiena.threads = 1`).
  - Otherwise `z$mlChains = 1`.
- **`R/maxlikec.r:21` (`maxlikec`), `mlThreadable` (`:176`):** every ML
  iteration of phases 1–3 (one `maxlikec` call) now goes through
  `mlChainsThreaded` with one iteration and one chain per period:
  - the periods run in parallel threads, replacing the per-period PSOCK
    parallelism above;
  - each period continues its single stored chain, exactly as `mlPeriod` does;
  - only the random numbers differ (thread streams). **This changes ML theta
    within Monte Carlo error**: phases 1 and 2 now also use the thread
    streams.
  - Not used with `RSiena.threads = 1`, a cluster, `byGroup`, likelihoods,
    chains or the chain store (Bayes, lrt, importance sampling, multi-group
    likelihoods): those keep `mlPeriod`.
- **`R/phase3.r:675-680`:** phase 3 uses `z$mlChains` chains. Batches are
  `max(32, 4 * chains)` iterations (`x$mlBatchSize` overrides this). With one
  chain, phase 3 is one chain as before, with the periods in parallel.
- `man/siena.Rd` (Details, "Threads") was updated.

### 18.2 ML probability of a ministep: normalize only the alter needed (item 3; bit-identical)
`NetworkVariable::calculateTieFlipProbabilities(int onlyAlter = -1)`
(`NetworkVariable.cpp:1189`, `.h`). In the ML Metropolis–Hastings steps
`NetworkVariable::probability` (`:2500`) needs neither scores nor derivatives,
and uses only the probability of the ministep's alter. It now passes that
alter. After the total is known, only that entry is normalized (`:1535`), with
the same `* reciprocalTotal` as the loop over all m alters, which is skipped.
Not for settings models (`permIter`), nor when scores or derivatives are
needed, since `accumulateScores` / `accumulateDerivatives` read all entries.
`randomMiniStep` and the forward simulation still normalize all entries.

Also (`:1588`): the `Rprintf` diagnostics before the "total probability
non-positive" exception are now part of the exception message, because this
code also runs on worker threads, where R's API must not be called. The
iterator is now deleted before the throw (it leaked).

Gain: about 1.5% of ML time (ml_check `net`, serial: 29.0 s → 28.6 s).

### 18.3 Statistics after a simulated period: fewer network copies (item 5; bit-identical)
After every simulated period `StatisticCalculator` built new networks from
the data:
- **`calculateStatisticsInitNetwork` (`StatisticCalculator.cpp:325-337`):** it
  cloned the current network, then subtracted the missing ties of both ends
  of the period and overwrote the structural values of both ends. When those
  four networks have no ties (the usual case), the clone equals the current
  network. Now the current network itself is used. The clean-up at the end
  of `calculateStatistics` (`:464-470`) deletes the network only if it is not
  the current one.
- **`calculateNetworkRateStatistics` (`:1198-1218`):** it cloned the observed
  start network, overwrote structural values, and built the symmetric
  difference network, all to obtain the basic rate distance. When there are
  no structural values, no settings, no other rate effects and no
  `parallelRun`, only the count is needed. The new `symmetricDifferenceCount`
  (`NetworkUtils.cpp:48`, `.h`) counts it with the same merge as
  `symmetricDifference`, without building any network.

Nothing is cached, so nothing is shared between threads. Gain: about 2% for
n = 300 (bench_large, serial: 9.75 s → 9.57 s, mean of 2 runs).

### 18.4 Verification
- **Serial (`RSiena.threads = 1`), against Step 17 / Step 14:**
  - run_examples: all 10 runs IDENTICAL to `dev_step14_v2.rds`;
  - `ml_check.R`: net, missing, netbeh IDENTICAL;
  - `effects_identity.R`: 5 groups IDENTICAL;
  - new `dev/verify/missing_check.R`, old build vs new: IDENTICAL. Model A
    has missing ties, structural ones and zeros, and a covariate rate effect;
    model B has missing ties only. These cover the old paths of 18.3, and
    `effects_identity`/run_examples cover the new ones.
- **ML with `nbrNodes = 4`:** 2 and 4 threads IDENTICAL.
- **ML default vs serial** (s50, 3 waves, transTrip + inPop, nsub = 3,
  n3 = 1000, seeds 11–13; 10 runs at the same time, so the times are only
  relative):

| | rate 1 | rate 2 | density | recip | transTrip | inPop | time |
|---|---|---|---|---|---|---|---|
| serial | 6.01–6.35 | 5.10–5.36 | −2.42 – −2.35 | 2.17–2.28 | 0.73–0.76 | −0.105 – −0.081 | 195 s |
| default (`nbrNodes = 1`) | 6.31–6.55 | 5.00–5.41 | −2.35 – −2.33 | 2.19–2.32 | 0.72–0.74 | −0.109 – −0.096 | 141 s |
| `nbrNodes = 4` | same theta as default (phases 1–2 are the same) | | | | | | 111 s |

  The theta ranges overlap (se of the rates 0.6–0.9, of the others
  0.06–0.2). The standard errors agree as in 17.4. The rate se is noisy in
  every variant; one `nbrNodes = 4` run gave NA for the first rate's se (its
  information estimate was not positive), as serial runs also do at times.
  Lag-1 autocorrelation of the phase 3 scores: 0.4–0.5 with one chain,
  0.04–0.08 with 4 chains.

---

## Benchmark — default `siena07()` on the s50 data after Step 18 (no code change)

### B.1 Set-up (`dev/verify/bench_s50.R`, new)
`Rscript dev/verify/bench_s50.R <lib> <out.rds> [reps] [threads|default]`.
Default `sienaAlgorithmCreate()` (nsub 4, n3 1000; seed 1000 + rep), s50
with 3 waves, three models:
- `net`: friendship, default effects + transTrip (conditional estimation);
- `netbeh`: + drink (egoX, altX, simX of drink; avAlt for drink);
- `ml`: `net` with `maxlike = TRUE`.

Three reps each, run one after the other on an otherwise idle machine
(20 logical cores), for: the original package (`lib_baseline`), the current
package with `RSiena.threads = 1` (serial) and the current package with the
default settings (threads, here 8). (A first version of the script saved its
`.rds` in `tempdir()`; fixed by resolving the output path before `setwd`.
The numbers below come from the logs.)

### B.2 Results (mean elapsed seconds of 3 reps)

| model | original | current, serial | current, default |
|---|---|---|---|
| net | 4.41 | 1.98 (× 2.2) | 0.85 (× 5.2) |
| netbeh | 12.98 | 4.76 (× 2.7) | 2.38 (× 5.5) |
| ml | 400.2 | 155.1 (× 2.6) | 91.0 (× 4.4) |

- Serial: theta of all 9 runs identical to the original (as printed to 3
  decimals; the steps that changed results, 13, do not apply to these
  effects).
- Default: theta within Monte Carlo error of the original. Differences of
  the 3-rep means: ml rate 1 0.15 and rate 2 0.05 (se ≈ 0.7), other ml
  parameters ≤ 0.01; netbeh ≤ 0.03; net ≤ 0.01.
- ML default uses only 2 threads (s50 has 2 periods, one chain each); with
  `nbrNodes = 4` phase 3 also runs 4 chains per period (Step 18).

### B.3 Where the time goes now
- R level (`Rprof`, default): `.Call` is 71 % (net), 82 % (netbeh) and 98 %
  (ml) of the sampled time; the largest R function in ML is
  `reformatDerivs` (1.7 %, S4 `Matrix` arithmetic).
- C++ (`-DSIENA_PROFILE`, serial): ML phase 2 is 59 % and phase 3 40 % of
  the ML time. Within `mlPeriod`, 97 % is in the MH steps
  (`insertPermute`/`deletePermute`), which in turn are `Net::probability`
  (≈ 100 M calls, each the contributions of all 50 alters and the
  normalising sum). Constructing the `MLSimulation` per iteration is
  negligible. In the forward models a ministep costs ≈ 2.5 µs, mostly tie-flip
  contributions (0.6 µs of effects) and the probabilities.

### B.4 Candidates reviewed afterwards
- More ML phase 3 chains without `nbrNodes`: rejected (no parallelization
  that the user did not ask for; see Step 19).
- Skipping `calculateRates` in the ML steps when rates are constant: not
  needed. `DependentVariable::calculateRates` (`DependentVariable.cpp:690`)
  already returns at once when `constantRates()` and the rates are valid;
  they are invalidated by composition changes and structural changes
  (`NetworkVariable.cpp:441-515`), the events on which `canMakeChange` can
  change. What is left is the loop over the variables and the sum
  (`EpochSimulation.cpp:469`); the 4–5 % in the profile was mostly the
  profiler's own cost. The likelihood would not change, but neither would
  the time much.
- `reformatDerivs` in base matrices, `getScores` through the parsed specs:
  Step 19.
- The commented-out settings code in
  `NetworkVariable::calculateTieFlipProbabilities`: kept (the authors left
  it there; it costs nothing).

---

## Step 19 — no threads unless the user asks; `reformatDerivs`; `getScores`

(Step 20 removed `options(RSiena.threads)` and the other thread options:
threads exactly when `nbrNodes >= 2`.)

### 19.1 Threads only with `nbrNodes` (or `RSiena.threads`)
Parallelization is the user's decision. Step 16 had made the threaded
simulation the default (threads = physical cores, at most 8) and Step 18 ran
the ML periods in threads by default. Now, without `nbrNodes` (with
`useCluster = TRUE` for `siena07`) and without `options(RSiena.threads)`,
everything is serial, exactly as in the original package (same random
numbers, same results).
- `R/simstatsc.r:178-217`: `sienaThreads()` is the option `RSiena.threads`
  or 1 (was: `sienaDefaultThreads()`); `sienaThreadedPath()` is
  `sienaThreads() > 1`. `sienaDefaultThreads()` and its cache
  `sienaThreadsEnv` are removed. New `sienaSerialRequested()`
  (`options(RSiena.threads = 1)` given), used where Step 18 tested
  `sienaThreadedPath()` to keep the PSOCK cluster for ML.
- `R/robmon.r:86-104`: ML with `nbrNodes >= 2` sets
  `z$mlThreads <- max(nbrNodes, sienaThreads())`, so that the ML threads come
  from `nbrNodes` (before, the default thread count); the Report line names
  them. `robmon.r:470` (`sienaMLNodesAsThreads`) uses
  `!sienaSerialRequested()`.
- `R/phase1.r:710` (`makeZsmall`): copies `z$mlThreads`.
- `R/maxlikec.r:173-191`: `mlThreadable` is TRUE only with `z$mlThreads`
  (nbrNodes) or `RSiena.threads > 1`; `maxlikecThreaded` uses `z$mlThreads`
  threads when given.
- `R/phase3.r:658-675, 816-818`: comments; the ML batch call takes its
  thread count from `z` (`maxlikecThreaded` default).
- The `nbrNodes` method of moments threads (Step 10,
  `z$nodeThreads = max(nbrNodes, sienaThreads())`) are unchanged: with the
  default this is now `nbrNodes`.
- `man/siena.Rd` (Details, "Threads"): rewritten accordingly.
- `tests/newparallel.R`, `tests/newparallel.Rout.save`: Step 16's
  `options(RSiena.threads = 1)` lines removed again (the files are as in the
  original package); the output matches the `.Rout.save` apart from the R
  version and timing lines.

### 19.2 `reformatDerivs` (`R/maxlikec.r:266-337`)
It formed the ML derivative matrix with S4 `Matrix` arithmetic, two
operations per period and variable, each of which converts the base matrix
and tests symmetry (1.7 % of the ML time, ≈ 2.6 ms per call). The sums are
now formed in base matrices, in the same order, and converted once at the
end by one Matrix operation on the same zero matrix as before,
`zero - (-m)` (exactly m). This keeps the class of the old result, which
Matrix chooses by size: `dsyMatrix` (dense) for x7 (4 × 4), `dsCMatrix`
(sparse) for ex5 and larger models. (A first version converted always to
`dsCMatrix`; run_examples showed that x7's stored `sdf` then had another
class, with the same values.) Checked on 840 random inputs, 2 to 24
parameters, one or two variables, one to three periods, byWave and not,
with NA, NaN and zero blocks: `identical()` to the old result, including
class and the `dff2` list; about 3× faster. (It also removes the warning
"implicit list embedding of S4 objects is deprecated" of `dff2[] <- tmp`
with `byWave`.)

### 19.3 `getScores` (`src/siena07internals.cpp:2101-2113`)
`getScores` (used by `mlPeriod` and `getChainProbabilities`) duplicated
`parseMLScoreSpecs` + `computeMLScores` of Step 17. It is now these two calls,
as `getStatistics` is since Step 9; about 100 lines less. The only
difference: an unsupported (non-basic) rate effect throws a
`std::domain_error` (turned into an R error by the entry point) instead of
calling `Rf_error`. Comments of the two functions updated.

### 19.4 Verification (default settings, no `RSIENA_THREADS`)
- run_examples, all 10 runs: every stored component (theta, covtheta, sf,
  sdf, ...) IDENTICAL to `dev_step14_v2.rds` (the serial reference; x8/x9
  use `nbrNodes`, which runs in threads as in Step 14).
- `ml_check.R` (3 ML models), `effects_identity.R` (5 groups),
  `missing_check.R` (2 models): IDENTICAL to the serial references of
  Step 18 (`ml_w3_serial`, `eid_w3`, `mis_new`).
- ML, s50, `nbrNodes = 4`, no option: theta, se and sf IDENTICAL to Step 18
  with `RSiena.threads = 4` (so the ML threads now come from `nbrNodes`);
  60 s on an otherwise idle machine.
- `tests/newparallel.R` (original form): output equals `.Rout.save` apart
  from the R version and timing lines.
- So a default `siena07()` call gives exactly the results of the original
  package again. Its speed is that of the "serial" column of the benchmark
  (B.2: s50 net × 2.2, netbeh × 2.7, ML × 2.6 against the original); the
  "default" column there now needs `nbrNodes` or `RSiena.threads`.

---

## Step 20 — no options for threads: threads exactly when nbrNodes >= 2

### 20.1 The decision
The user sets `nbrNodes` to use that many cores; how RSiena uses them is not
the user's concern. So there are no options about threads, no new arguments
and no messages in `siena07()`: with `nbrNodes >= 2` (and `useCluster = TRUE`
for `siena07`) and no cluster given in `cl`, the work runs in `nbrNodes`
threads; otherwise it is serial, as in the original package. A cluster given
in `cl` is used as before (PSOCK); so is the PSOCK cluster for the cases the
threads do not cover (finite differences, chains, change contributions,
phase2imp, the chain store, as since Step 10/18).

### 20.2 Changes
- `options(RSiena.threads)` removed (Steps 9/16/19): `sienaThreads()`,
  `sienaThreadedPath()`, `sienaSerialRequested()` deleted from
  `R/simstatsc.r`. With them the code paths that only this option reached
  are gone: the threaded single simulation in `simstats0c`
  (`simstatsc.r`, before `C_forwardModel`) and the threaded phase 1/3
  batches for one simulation per iteration in `doPhase1or3Iterations`
  (`R/phase3.r:658-669, 801-811` of Step 19). `simstats0cThreaded`
  (`simstatsc.r:208`) has no default for `threads`; its only callers pass
  `z$nodeThreads` (`simstatsNodes`).
- `options(RSiena.nodeThreads)` removed (Step 10/18): `sienaNodesAsThreads`
  and `sienaMLNodesAsThreads` (`R/robmon.r:460, 471`) no longer read it.
- `options(RSiena.nodeScaling = "legacy")` removed (Step 10):
  `nodeScaling()` (`R/siena07.r:977`) is the Step 10 rule only.
- Hidden algorithm-object fields `x$parallelChunkSize` (Step 2) and
  `x$mlBatchSize` (Step 17) removed (`R/phase3.r:653, 667`).
- `R/robmon.r:69-95`: `z$nodeThreads` and `z$mlThreads` are `nbrNodes`
  (before `max(nbrNodes, sienaThreads())`); the two Report lines ("... run
  in k threads", "Maximum likelihood: phase 3 uses ...") removed.
- `R/maxlikec.r:173-192`: `mlThreadable` needs `z$mlThreads`;
  `maxlikecThreaded` uses `z$mlThreads`. Comments in `maxlikec` updated.
- `man/siena.Rd`: the "Threads" paragraph removed; the file is as in the
  original package.
- dev scripts: `threads_check.R` deleted (it tested `RSiena.threads`);
  `RSIENA_THREADS`, `RSIENA_NODETHREADS`, `RSIENA_NODESCALING` handling removed
  from `run_examples.R`, `ml_check.R`, `effects_identity.R`,
  `missing_check.R`, `nodes_many.R`; `nodes_check.R` and `nodes_many.R` run
  the PSOCK comparison with a cluster given in `cl`, and the determinism test
  of `nodes_check.R` is now "same seed twice"; `bench_large.R` and
  `bench_s50.R` take `nbrNodes` instead of a thread count.

### 20.3 Verification
- run_examples, all 10 runs (x8/x9 with `nbrNodes = 2`): every stored
  component IDENTICAL to `dev_step14_v2.rds`.
- `ml_check.R`, `effects_identity.R`, `missing_check.R`: IDENTICAL to the
  serial references (as in 19.4).
- ML, s50, `nbrNodes = 4`: theta, se, sf IDENTICAL to Step 18
  (`RSiena.threads = 4`) and Step 19.
- `bench_s50.R` with `nbrNodes = 4`, 1 rep: theta and se of all three models
  IDENTICAL to the Step 19 build. Times (s), against the original package
  serial (B.2): net 4.41 → 0.97, netbeh 12.98 → 2.95, ML 400 → 78.
- `tests/newparallel.R`: output equals `.Rout.save` apart from the R version
  and timing lines.
- A PSOCK cluster given in `cl` (`nbrNodes = 2`) still works. (`siena07`
  stops a cluster given in `cl` itself, as in the original package; the dev
  scripts therefore do not stop it again.)

---

## Step 21 — no `Rprintf` off R's thread; one per-period core; dev/verify cleaned

### 21.1 No R API calls from worker threads
`Rprintf` (like every R API function) may only be called from R's main
thread. Some diagnostics on paths that also run in the worker threads
(Steps 9, 10, 17, 18) still called it. Results do not change.
- `src/utils/Utils.h:127-131`, `Utils.cpp:66-77`: new `setRThread()`, which
  records the calling thread's id, and `onRThread()`.
- `src/init.cpp:99`: `R_init_RSiena` calls `setRThread()`, so R's thread is
  the one that loads the package.
- `src/model/variables/NetworkVariable.cpp:1636, 1675, 1745, 1752`: these
  four places printed details with `Rprintf` and then threw. The details are
  now in the exception's message (helper `nanScoreMessage`, line 60), so
  nothing is printed off R's thread. The entry point turns the message into
  an R error on R's thread; in the threaded paths `WorkerPool` rethrows it
  there (21.2).
- `src/model/variables/BehaviorVariable.cpp:828, 841, 857, 869, 1001, 1005`
  (NaN in the score products) and `src/model/EpochSimulation.cpp:896` (loglik
  not finite): these print only and do not throw. They now print only on R's
  thread, so serial runs show exactly what they showed before.

### 21.2 One per-period core for the serial and threaded entry points (`src/siena07models.cpp`)
`forwardModel` / `forwardModelThreaded` and `mlPeriod` / `mlChainsThreaded`
each repeated the work for one period and the thread handling. The shared
code is now in helpers in the anonymous namespace:
- `simulatePeriod` (line 175): `runEpoch`, then `State`, then
  `StatisticCalculator`, then statistics and scores. Used at lines 609 and
  883. The `returnActorStatistics` block of `forwardModel` builds its own
  `State`, as it did before.
- `setUpMLSimulation` (188): simple rates, permutation length, the
  probabilities for missing networks / behaviour, and the copy of the start
  chain.
- `runMLSteps` (203): the MH steps without scores, then the last
  `runEpoch` with the scores and derivatives asked for, then
  `updateProbabilities`.
- `finishMLChain` (217) and `copyMLCounts` (225): the state differences, and
  the accept / reject / abort counts.
- `class WorkerPool` (245): starts the threads, catches an exception in each
  thread (and a failure to start a thread), and rethrows the first one on
  R's thread (`rethrowFirst`). It replaces two copies of the
  mutex / first-error / atomic-flag code (`forwardModelThreaded` line 852,
  `mlChainsThreaded` line 1343). In the ML function the exception is rethrown
  after the chains are stored, as before.
- `mlPeriod` (957) uses `setUpMLSimulation` (989) and `runMLSteps` (1040).
  `mlChainsThreaded` (1228) uses the same helpers (1374, 1376). The `Row`
  fields `missingNetwork` / `missingBehavior` and `pConstModel`, used only
  by the removed code, are gone.
- `getChainProbabilities` is not changed. It does not set the permutation
  length or the missing-data probabilities (0 MH steps), so
  `setUpMLSimulation` would change what it does.

The order of the operations and of the random draws is unchanged.

### 21.3 dev/verify cleaned
Removed:
- the untracked `.rds` outputs of earlier steps: `dev_step3` … `dev_step13`,
  `dev_step10_psock`, `dev_step9_serial`, `bench_*`, `bench2_*`;
- their logs;
- the `lib_native` and `lib_pgo` libraries of the compiler experiment.

The files named in the earlier steps are therefore no longer there; their
results are recorded here.

Kept:
- `baseline.rds` (tracked);
- `baseline_v2.rds` and `dev_step14_v2.rds`, the current references;
- `lib_baseline` and `lib_dev`;
- all scripts.

### 21.4 Verification
- run_examples, all 10 runs: every stored component IDENTICAL to
  `dev_step14_v2.rds`.
- `ml_check.R`, `effects_identity.R`, `missing_check.R`: IDENTICAL to the
  serial references.
- ML, s50, `nbrNodes = 4`: theta, se, sf IDENTICAL to Steps 18–20.
- `bench_s50.R` with `nbrNodes = 4`: theta, se, tconv.max of all three models
  IDENTICAL to Step 19/20. Times are unchanged (net 1.15 s, netbeh 3.28 s,
  ML 78.3 s, 1 rep).
- A PSOCK cluster given in `cl`: OK.
- `tests/newparallel.R`: output equals `.Rout.save` apart from the R version
  and timing lines.

---

## Step 22 — less duplicated code; profiler removed (all bit-identical)

In total 557 lines removed and 277 added in `src` and `R`.

### 22.1 One helper for the two-step path loops (`src/network/TwoStepPaths.h`, new)
Twelve batched functions of Steps 11/12 each had their own copy of the same
double loop: for every tie of the ego to an actor h that meets a condition,
add a weight of h to every j tied to h. The copies differed only in the
direction of each step, the condition and the weight. They now call
`addTwoStepPaths(egoTies, pSecond, secondOut, take, weight, acc)`, a
header-only template (`UnitWeight` for counts). The terms are added in the
same order as before, as `acc[j] = acc[j] + w`, so the results are
identical, including floating-point sums. Callers:
- generic functions: `SameCovariateInStar`, `SameCovariateOutStar`,
  `SameCovariateTwoPath`, `SameCovariateMixedTwoPath`,
  `DifferentCovariateInStar`, `DifferentCovariateOutStar`,
  `WeightedMixedTwoPath` (`values()`);
- effects: `CovariateTransitiveTriplets`, `SimilarityTransitiveTriplets`,
  `SameCovariateTransitiveTriplets`, `HomCovariateTransitiveTriplets`,
  `JumpCovariateTransitiveTriplets` (`calculateContributions()`).

The tests are unchanged, including their exact form: `> EPSILON` in
`DifferentCovariate*`, and `>= EPSILON` for "different" in
`SameCovariateTwoPath` / `MixedTwoPath`. Hom and Jump made one pass that
filled two count arrays; they now make two passes, one per array. These are
integer counts, so the result is the same.
`SameCovariateTransitiveReciprocatedTriplets` iterates over reciprocated
ties (`CommonNeighborIterator`) and is not changed.

### 22.2 Threaded entry points (`src/siena07models.cpp`)
- `WorkerPool::runTasks(nThreads, nTasks, makeBody)` (line 330) holds the
  task queue that `forwardModelThreaded` and `mlChainsThreaded` each had:
  the atomic counter, the stop after a failure, and the cap of the thread
  count at the number of tasks. Each thread calls `makeBody()` once, on its
  own thread, for a body that holds its state (simulation objects, the
  `ThreadRandomStream`, buffers). Used at lines 902 and 1355.
- `drawTaskSeed()` (276): the 64-bit task seed from two `unif_rand()`
  draws, in the same order as before (lines 864, 1340).
- `parameterCount(EFFECTSLIST)` (242): replaces three copies of the loop
  (lines 442, 1134, 1592).
- `allocateSims()` (254): the empty `sims[[group]][[variable]][[period]]`
  list of `forwardModel` (471) and `forwardModelThreaded` (953).

### 22.3 R: one node scaling factor (`R/siena07.r`)
`nodeScaling()` (line 972) returned the same value g three times (gain,
iterations, extra), stored in `z$nodeIterDivisor` and `z$nodeExtraDivisor`.
It now returns g. `siena()` and `siena07()` store it once as
`z$nodeScale` (lines 155, 393), and `AnnouncePhase` uses it (631, 641).

### 22.4 Profiler removed
Removed `src/utils/Profiler.h` (Step 4), its 46 `SIENA_PROFILE_SCOPE` /
`SIENA_PROFILE_DYNAMIC_SCOPE` lines and its 8 includes, in `MLSimulation`,
`Cache`, `BehaviorVariable`, `DependentVariable`, `NetworkVariable`,
`EpochSimulation`, `StatisticCalculator` and `siena07models`. They did
nothing in a normal build. The block in
`NetworkVariable::calculateTieFlipContributions` that existed only for the
per-effect scope is gone too. The profiles in Steps 4–8 and the benchmark
were made with it; to profile again, use an external profiler (for example
`perf`, or Very Sleepy on Windows).

### 22.5 Verification
Build with `--preclean`, no compiler warnings.
- run_examples (10 runs): every component IDENTICAL to
  `dev_step14_v2.rds`.
- `ml_check.R`, `missing_check.R`: IDENTICAL.
- `effects_identity.R`: IDENTICAL. It includes all 25 effects that use the
  changed functions (`homCovNetNet(In)`, `contrastCovNetNet(In)`,
  `allDifCovNetNet(In)`, `jumpFrom`, `jumpSharedIn`, the `*WWClosure` /
  `*WXClosure` / `*XWClosure` family, `toU`, `transTripX`, `simXTransTrip`,
  `sameXTransTrip`, `diffXTransTrip`, `homXTransTrip`, `homXTransRecTrip`,
  `jumpXTransTrip`).
- ML `nbrNodes = 4`: IDENTICAL.
- `bench_s50.R` with `nbrNodes = 4`: theta, se, tconv.max IDENTICAL; times
  unchanged (net 0.94 s, netbeh 3.00 s, ML 78.8 s).
- PSOCK via `cl`: OK.
- `tests/newparallel.R`: as `.Rout.save` apart from the version and timing
  lines.

---

## Step 23 — `returnDeps = k`: keep only k simulations

### 23.1 What
`returnDeps` (of `siena07` and `siena`) now takes:
- `FALSE`: no simulated dependent variables (as before);
- `TRUE`: those of all `n3` phase 3 iterations (as before);
- a whole number k ≥ 0: those of only k iterations, evenly spaced over
  phase 3. `k = 0` is `FALSE`; `k ≥ n3` is `TRUE`.

This makes it possible to estimate with many simulations (for example
`n3 = 5000`) but keep only, say, 1000 for `sienaGOF`. Memory then grows
with k and not with n3, which matters for large networks.

### 23.2 How
- `R/initializeFRAN.r:20-35`: a number is turned into `returnDeps = k > 0`
  and `returnDepsMax = k`; anything other than `TRUE`, `FALSE` or a whole
  number ≥ 0 is an error. `z$returnDepsMax` is set at line 1003.
  `z$returnDeps` stays logical, so all code that tests it is unchanged.
- `R/phase3.r:48-58`: with k < n3 (after n3 is rounded up to a multiple of
  `nbrNodes`), `z$depsKeep` marks the iterations `ceiling(i * n3 / k)`,
  i = 1..k. Spacing is ≥ 1, so these are exactly k different iterations,
  the last being n3. Evenly spaced rather than the first k: with ML the
  states then come from all along the chains, not k neighbouring ones.
- The simulations run exactly as with `returnDeps = TRUE`. The C++ code
  still returns the variables of every simulation, but phase 3 stores them
  only for kept iterations (`phase3.r:905, 933`); the others are dropped as
  their batch is consumed. Extra memory is therefore at most one batch (a
  chunk of up to 25 × `nbrNodes` simulations, 8 × `nbrNodes` with threads,
  or one ML batch). At the end the unused list slots are removed
  (`phase3.r:100-105`), so `sims` has exactly k elements, in order, and
  `sienaGOF` uses all k (`length(sims)`).
- Why not ask C++ for the variables of kept iterations only: with maximum
  likelihood the request itself changes the rate scores (Potential bugs
  5a). Asking only sometimes would mix the two and give estimates equal to
  neither `TRUE` nor `FALSE`. With the method of moments the request
  changes nothing.
- Phase 1 behaves as with `TRUE` (as before; it is short).
- `man/siena.Rd:56` (argument), `:305` (`sims` value) and
  `man/simstats0c.Rd` are documented.

### 23.3 Verification (`dev/verify/returndeps_check.R`, new)
s50 (network + behaviour for MoM, network for ML), n3 = 200, k = 30, same
seed, for serial, `nbrNodes = 4` (threads), a PSOCK cluster in `cl`, ML
serial and ML with `nbrNodes = 4`. In all five:
- theta, covtheta, sf of `k`, `k ≥ n3` and `TRUE` are IDENTICAL; `0`
  equals `FALSE`; with MoM `FALSE` also equals `TRUE`;
- `length(sims)` is k, and `sims` is IDENTICAL to `sims[ceiling(1:k * n3 /
  k)]` of the `TRUE` run; `k ≥ n3` gives IDENTICAL `sims` to `TRUE`;
- `sienaGOF` works on the k simulations (MoM; `sienaGOF` refuses ML
  results);
- `sims` takes 0.1 MB instead of 1.0 MB (s50; it is proportional to k/n3);
- `2.5`, `-1`, `NA`, `c(1, 2)` and `"yes"` give an error.

Regression: run_examples (10 runs), `ml_check.R` and `missing_check.R` are
IDENTICAL to the references, since the `TRUE` and `FALSE` paths are
unchanged.

---

## Step 24 — multiSiena 1.2.40 (Bayesian estimation) integrated, unchanged

### 24.1 What
multiSiena 1.2.40 (2026-10-03; `multiSiena_1.2.40.tar.gz`) is a separate
package that depends on RSiena (>= 1.6.6). It adds Bayesian random-effects
estimation for multi-group data: `multi_siena`, `multi_glue`,
`set_algorithm_mcmc`, `extract_sienaBayesFit`, `extract_posteriorMeans`,
`plotPostMeansMDS`, `multi_siena_table`, `test_parameter` for the results,
and `print` / `summary` / `simulate` methods for `sienaBayesFit`. It is
now part of RSiena itself; `library(RSiena)` is enough.

### 24.2 Baseline first (`dev/verify/multi_baseline.R`, `multi_compare.R`, new)
Before any change, multiSiena 1.2.40 was installed into
`dev/verify/lib_multi_baseline`, against the original RSiena
(`lib_baseline`), and run on six cases. The results were saved to
`dev/verify/multi_base_1.2.40.rds`, and two runs were identical:
- A: the model of multiSiena's `tests/estimateSiena.R` (10 groups, 3 random
  effects, seed 123). Also captured: `print`, `summary`, `shortBayesResults`,
  `plotPostMeansMDS`, `test_parameter(c(2, 3))` with its print,
  `extract_posteriorMeans` and `simulate(nsim = 10)`.
- B: the model of `?multi_siena` (8 groups, a fixed `egoX` effect as eta,
  seed 531, nmain = 30), with `summary` and `multi_siena_table`.
- C: B with `nbrNodes = 2`. In multiSiena this **fails**
  (`getProbabilitiesFromC` with a cluster; Potential bugs 9).
- D: `prevBayes = A`, which also **fails** (`endPhase1` not found;
  Potential bugs 10).
- E: A with `storeScores = TRUE`, plus `multi_glue(A, E)`.
- E2: `storeAll = TRUE`, which **fails** (Potential bugs 11).

`multi_compare.R` compares two such files entry by entry (numbers
`identical`, printed output line by line, ignoring lines with dates,
versions and times).

### 24.3 How
- R: `R/multi_siena.r`, `R/bayesTest.r`, `R/multiprint.r`,
  `R/multiGOF.r` and `R/set_mcmc.r` were copied from multiSiena. In
  `multiprint.r` the copy of `shortBayesResults` was removed; it is already
  in RSiena's `sienatable.r`, with the same code. A call
  `multiSiena::shortBayesResults` became `shortBayesResults`.
- The other R files of multiSiena (`globals.r`, `initializeFRAN.r`,
  `maxlikec.r`, `maxlikecalc.r`, `sienatable.r`, `zzz.R`,
  `RSienaRDocumentation.r`, `multiExtra.r`) are older or partial copies of
  RSiena files, so RSiena's own versions are used. RSiena's `makeZsmall` is a
  superset of multiSiena's. multiSiena's `splitDepvars` block in
  `initializeFRAN` was not ported; it is dead code in RSiena.
- multiSiena's `src/` is its own copy of the RSiena C++ code. It has an
  older SDE `basicScaleParameter`, and an `InAltersCovariateAverageEffect`
  that no effect uses. It is not needed: `multi_siena` uses only RSiena's
  entry points.
- `NAMESPACE`, lines 30-32: exports `multi_siena`, `multi_glue`,
  `set_algorithm_mcmc`, `extract_sienaBayesFit`, `extract_posteriorMeans`,
  `plotPostMeansMDS`, `multi_siena_table` and `shortBayesResults`.
  - Line 41: `MASS` now also imports `cov.rob`, `cov.trob`, `cov.mcd` and
    `isoMDS`. The missing `isoMDS` was found with a `codetools` check of the
    globals.
  - `stats` gains `simulate` (line 55).
  - Lines 135-141: S3 methods `print`, `summary`, `simulate` and
    `test_parameter` for `sienaBayesFit`, `print.summary.sienaBayesFit`,
    and `print` and `plot` for `multipleBayesTest`.
- `man/`: `bayesTest.Rd` (its `\alias{test_parameter}` removed: RSiena
  documents the generic), `extract_sienaBayes.Rd`, `multi_siena.Rd`,
  `print.bayesTest.Rd`, `print.sienaBayesFit.Rd`, `smallNetworks.Rd`, and
  `simulate.Rd` renamed to `simulate.sienaBayesFit.Rd`
  (`\name{simulate.sienaBayesFit}`). `multiSiena-package.Rd` was not
  copied.
- `data/smallNetworks.rda` (xz) is the example data.
- `tests/multiSiena.R` is multiSiena's `tests/estimateSiena.R` with
  `library(RSiena)`, and `tests/multiSiena.Rout.save` was made with the
  current build (Step 25).

### 24.4 Verification
The same R files were added to the **original** RSiena (`2c36ea4`,
source in `dev/multisiena/rsiena_ref`, library `dev/verify/lib_multi_ref`).
`multi_compare.R` against multiSiena 1.2.40 gives **IDENTICAL** for every
entry: A with all its prints, B, its summary and table, E and the glued
result. C, D and E2 fail with the same errors. The integration therefore
changes nothing.

On the current `robert` build, the results cannot be bit-identical to
multiSiena. Step 6's fast `exp` changes the last bits of the
probabilities, and the Bayesian MCMC amplifies any difference: the initial
theta already differs by 2e-16. The current build with the unchanged
integration was saved as `dev/verify/multi_dev_plain.rds`. It is the
reference for Step 25, and Step 25.5 compares it with multiSiena
statistically.

## Step 25 — multi_siena: faster MCMC steps, cached log likelihoods, threads for nbrNodes

### 25.1 Where the time went
Profile of model B: about half in `.Call`, the rest in R. Every MCMC step
(one per `nrunMH` in `MCMCcycle`) did the following:
- the MH steps of the chains through `z$FRAN` (`maxlikec`), which also
  computed scores, and in the last run derivatives. The Bayesian code uses
  only the acceptance counts;
- `getProbabilitiesFromC` four times: for the old and the new parameters,
  in `sampleVaryingParameters` and in `sampleConstantParameters`. Each
  call loops over groups × periods in R, with one `.Call` per period;
- with `nbrNodes >= 2`, a PSOCK cluster, which does not work (Potential
  bugs 9).

### 25.2 C++: two entry points for all groups and periods (`src/siena07models.cpp`)
- Lines 386-460 (anonymous namespace): `BayesRow`, one simulation per
  row of `callGrid` (group, period), and `buildBayesRows`. For each row,
  `buildBayesRows` sets the parameters of the row's group from `THETAMAT`
  (`updateParameters`), builds an `MLSimulation` for it, and calls a set-up
  function. The effects copy their parameters when they are built
  (`Effect.cpp:27`), so rows of different groups can be built one after
  the other and then run independently. Afterwards each group's own basic
  rates are set again from its first non-`NA` value. `DependentVariable::
  initialize(period)` reads the rates per group, and `updateParameters`
  sets only those of one group.
- `bayesChainSteps` (lines 1611-1726): for every row, the set-up takes the
  chain from the store (`setUpMLSimulation`), with no scores and no
  derivatives. It does `nrunMH[row]` MH steps (`runMLSteps`), finishes the
  chain (`finishMLChain`), and puts it back in the store, as `mlPeriod`
  does. It returns the accept / reject / abort counts per row, in the form
  `maxlikec` gave them.
  - Serially (one thread) the random numbers come from R's generator in
    the same order as before.
  - With threads, each row gets its own stream (`ThreadRandomStream`),
    seeded in row order from R's generator (`drawTaskSeed`), and the rows
    run through `WorkerPool::runTasks`. The result therefore does not
    depend on the number of threads or their scheduling. The chains are
    stored in row order afterwards.
- `bayesLoglik` (lines 1728-1789): the log likelihood of the stored chain
  for every row (`simpleRates`, a copy of the last stored chain,
  `calculateLikelihood`). This is `getProbabilitiesFromC(z)[[1]]` in one
  call. It uses no random numbers, so it is the same in any number of
  threads.
- `src/siena07models.h:53-61` (prototypes) and `src/init.cpp:68-69`
  (registration).

### 25.3 R (`R/multi_siena.r`, `R/phase1.r`)
- `MCMCcycle` (lines 286-291): `ans <- bayesChainSteps(zsmall)` replaces
  the `z$FRAN` call and the switching of `z$Deriv`. The serial random
  numbers are the same, so the results are IDENTICAL.
- Log likelihoods are kept (lines 499-505, 537, 572-574, 603, 606-645, 803).
  `currentLoglik()` returns the stored log likelihoods of the current
  `z$thetaMat` if there are any (`logpCache`, checked with `identical`),
  and calls `bayesLoglik` otherwise. After a proposal, `keepLoglik` stores,
  per group, the value that belongs to the parameters that are now
  current (accepted or rejected). The MH steps of the chains clear the
  store (line 291). Result: 3 log likelihood calls per MCMC step instead of
  4 (the old ones of `sampleConstantParameters` are those just computed
  for `sampleVaryingParameters`). Because the same function computes the
  same numbers, the results are IDENTICAL.
- Lines 2506-2541: `bayesThreads`, `bayesChainSteps` and `bayesLoglik`
  (the R wrappers; `bayesLoglik` sums per group as
  `getProbabilitiesFromC` did).
- **Threads for `nbrNodes >= 2`** (lines 1099-1103 for `prevBayes`, and
  2368-2372 in `initializeBayes`). `z$bayesThreads <- nbrNodes`, no PSOCK
  cluster, `z$int2 <- 1`; the `stopCluster` block at the end was removed.
  `R/phase1.r:711`: `makeZsmall` passes `bayesThreads` on.
  - The startup `siena()` call (initial global estimate) already uses
    `nbrNodes` as threads (Step 20).
  - `man/multi_siena.Rd`: `nbrNodes` documents the threads. Results are
    reproducible for a seed, are the same for every `nbrNodes >= 2`, and
    differ from `nbrNodes = 1` (other random numbers). `clusterType` is
    "not used any more".
- **Crash fixed** (Potential bugs 10): `endPhase1` and `endPhase2` (lines
  1206-1211) are now computed for both the warming branch and the
  `prevBayes` branch. Before, `prevBayes` stopped with "object 'endPhase1'
  not found". This changes no result of a run that worked before.
- `acceptsEta` (line 264) is local. It was assigned with `<<-`, which wrote
  a copy into the user's global environment; only the local copy was used.

### 25.4 Verification
- **Against the unchanged integration** (`multi_dev_plain.rds`): A with
  all its prints, B, E and the glued result are **IDENTICAL** after each
  of the three stages (chain steps, cache, threads). C (`nbrNodes = 2`) and
  D (`prevBayes`) now give results instead of errors. E2 fails as before.
  Elapsed times (serial): A 2.5 → 2.3 s, B 9.3 → 8.5 s.
- **Threads** (`dev/verify/multi_threads_check.R`, new; model B started
  from a `siena()` `prevAns` with n3 = 500, so the startup estimation is
  skipped):
  1. `bayesLoglik` forced to 4 threads, everything else serial: IDENTICAL
     to serial.
  2. `nbrNodes = 2`, `3` and `2` again: IDENTICAL to each other, and
     different from serial (other random numbers).
  3. 468 MCMC steps: 1404 log likelihood calls (3.00 per step) instead of
     1872.

  This check found that `makeZsmall` dropped `bayesThreads`, so the MH
  steps had run serially. That is fixed (`phase1.r:711`). With these tiny
  groups (5 actors), `nbrNodes = 2` takes 2.6 s against 3.2 s serially.
- **Against multiSiena 1.2.40** (25.5): the same Markov chain. With
  rounded proposal covariances the paths are identical to 1e-14.
- Regression: run_examples (10 runs) IDENTICAL to `dev_step14_v2.rds`;
  `tests/newparallel.R` as its `.Rout.save` apart from the timing.
- `tests/multiSiena.Rout.save` was made with the current build.

### 25.5 Statistical comparison (`dev/verify/multi_stat_check.R`, new)
Model B with longer chains (nwarm = 20, nmain = 300, nrunMHBatches = 10),
12 seeds, for multiSiena 1.2.40 (`lib_multi_baseline`), dev serially and dev
with `nbrNodes = 4`. Compared: the mean over seeds of the posterior means
of mu, eta and the diagonal of Sigma (`multi_stat_compare.R`, new; the
standard error comes from the spread between seeds).

The first comparison looked bad. dev (serial) against multiSiena gave
|z| up to 4.2, for mu(density) −1.97 against −1.81 and mu(recip) 2.35
against 2.07, about 0.4 posterior sd. `nbrNodes = 4` gave |z| up to 3.6 for
the same parameters. So the cause was tracked down:
- **ML with `prML = 2`** (the moves multi_siena uses; `ml_check.R` uses
  `prML = 1`): `dev/verify/ml_prml2_check.R` (s50) and
  `ml_groups_check.R` (the 8 groups of model B), both new. Original and
  dev agree to 6e-17 and 4e-16 in theta after a whole estimation.
- **The initial global estimate** (`multi_startup_check.R`, new): the
  same for all 12 seeds to 4e-15.
- **The path from a fixed start** (`multi_fixedstart.R`, `multi_trace.R`,
  new): the random-number state is identical at the first proposal, but
  the proposals of 2 of 8 groups differ. `mvrnorm` draws through an
  eigendecomposition of the covariance matrix. `proposalCov` differs by
  1.2e-14 between the versions, and that is enough to flip the sign of an
  eigenvector, so the same random numbers give another draw. The
  distribution of the draw is the same; only the path diverges.
- **With every `mvrnorm` covariance rounded to 1e-10** (`ROUNDSIGMA=1`,
  in both versions) the two versions follow the same path. All 666 log
  likelihood calls of dev match those of multiSiena: same theta, log
  likelihoods within 1.4e-14. Over the 12 long seeds, the posterior means
  and sds of multiSiena and dev agree to the 3 decimals printed.
- **Calibration:** multiSiena against multiSiena with rounded covariances
  is the same code with other draws. It shows the same pattern as
  multiSiena against dev: z = −2.3 (mu density), 2.6 (mu recip), 2.4
  (Sigma). The posteriors of these tiny groups (5 actors) have heavy tails:
  the posterior sd of the rate variance is about 10. Twelve seeds are
  therefore not enough for a z test, and the unrounded multiSiena runs
  happen to lie at one side.

Conclusion: the current code computes the same Markov chain as multiSiena
1.2.40; the differences are those between random-number paths.

Elapsed time, 300 main iterations (3–4 runs in parallel on the machine):
multiSiena 27.6 s, dev 19.1 s serially (×1.45). With `nbrNodes = 4` it is
also 19 s: with 8 groups of 5 actors a period takes microseconds, so the
threads gain nothing here. They pay off for larger groups.

## Step 26 — multi_siena: profile of the chain steps; optional adaptive direction sampling

### 26.1 Optimizations of the ML chain steps: none left that keep the results
Profile of the medium model (6 groups of 50 actors, `dev/verify/
multi_profile.R`, instrumented build not committed): 92–98% of the time is
in the MH steps of the chains (`bayesChainSteps`); per ministep probability
1.05 µs, of which tie flip probabilities 0.95 µs; `setStateBefore` 16%,
already incremental (Step 15). The number of evaluations is set by the
algorithm (a move scans the interval between ministeps of the same option).
`improveMH` (57% of the MCMC) cannot be shortened without changing results.
So no further bit-identical gains; the lever is the threads (Step 25):

| nbrNodes | total (nmain 10) | chain steps |
|---|---|---|
| 1 | 126–140 s | 128 s |
| 3 | 47 s | – |
| 6 | 40–46 s | 33 s |

From 3 to 6 threads gains little: the 6 rows (group × period) differ in
length (waves 1→2 against 2→3), so the longest row bounds a call, and the
R-side steps (startup, sampling) are serial.

### 26.2 Adaptive direction sampling (ADS), optional (`adsChains = 1` is the default: unchanged)
**What.** `set_algorithm_mcmc(adsChains = 1, adsGamma = NULL,
adsGammaRandom = TRUE)` (`R/set_mcmc.r:22, 43-54`). With `adsChains = K >=
4`, after the first `improveMH` the estimation continues with a population
of K chains (as Bergm's ADS; differential evolution MCMC, ter Braak 2006).
Each chain has its own parameters (thetaMat, mu, Sigma), scale factors and
SAOM chains (augmented data). Every iteration each chain makes the usual
steps (chain MH steps, random walk proposals, Gibbs for mu and Sigma), then
a proposal `theta + gamma*(theta_a - theta_b) + e` for the varying
parameters of each group (accepted per group) and one for eta; a and b are
two chains of the other half of the population, the halves are updated in
turn (Bergm's blocked scheme), so a and b do not change while used; `e` is
normal with variance 0.01 × the tuned random walk proposal. Each chain's
step keeps its own posterior invariant. Chain 1 gives the usual results;
`adsThinParameters`, `adsThinPosteriorMu/Eta/Sigma` hold all chains
(last dimension), `adsAccepts`/`adsProposals`, `adsThinAcceptance`
(per iteration), `adsGammaFactor`, `adsStartThetaMat`.
Not available with `prevBayes`, `incidentalBasicRates`,
`priorRatesFromData < 0`, `storeScores` (stop with a message).

**gamma.** `adsGamma = NULL`: 2.38/sqrt(2d) (d = parameters proposed
together) times a factor adapted during the warming phase as in Bergm
(`log factor += (acceptance - targetMHProb)/(n+1)^0.6`, gamma kept in
[0.001, 10]), fixed from the second `improveMH` on, so the main phase is a
Markov chain with fixed proposals. A number for `adsGamma` is used as is.
`adsGammaRandom = TRUE` draws gamma per proposal uniformly in [0.5, 1.5] ×
gamma. The acceptance depends also on the distance to the stationary region
and on the step length (members far apart give long steps), so it is
recorded per iteration (`adsThinAcceptance`) and judged in the main phase.

**Starting values.** Chains 2..K: chain 1's parameters plus normal
perturbations with the tuned random walk covariance (`scaleFactors *
proposalCov`, `scaleFactorEta * proposalC0eta`); then mu and Sigma drawn
given them. First the covariance of the initial groupwise estimates
(`proposalCov`) was used: that is 0.8–1.9 posterior sd (25 actors) and up
to 4.6 (5 actors) per coordinate, independent per group, which also inflated
Sigma; those chains started far off. Now: median distance from chain 1
0.4–0.7 posterior sd, largest coordinate over all groups about 2–2.5 sd.

**How.**
- C++ (`src/siena07models.cpp`): `bayesChainIndex` (466) selects the stored
  chain of member m of K: element `size - K + m` of the chain store, so
  `c(0, 1)` is `back()` as before; `bayesReplaceChain` (485) replaces it in
  place (for the last one the same as `deleteLastChainStore` +
  `chainStore`). `bayesChainSteps` (1647) and `bayesLoglik` (1769) take
  `MEMBER = c(member, K)`; `bayesCopyChains` (1831, new) appends K−1 copies
  of each last chain. `src/init.cpp` (8, 7, 4 arguments),
  `src/siena07models.h`.
- R (`R/multi_siena.r`): `MCMCcycle` (279) split into `startCycle` (312),
  `cycleIteration` (333), `endCycle` (420), same order of random numbers
  (`acceptsEta` now in `zm`); ADS: member state swap (`adsFields` 446,
  `adsSave`, `adsLoad`), `adsStart` (479), `adsTuned` (558), `adsGammaDraw`
  (573), `MCMCcycleADS` (585), `adsMove` (622, gamma adaptation),
  `adsStepMember` (659); storage in `storeData` (119); set-up 1162, 1196,
  1254, 1347, 1466; `bayesMember` (2904). `R/phase1.r:712-713`:
  `makeZsmall` copies `adsMember`, `adsChains`.
- In ADS mode the chain steps use the member's current parameters
  (`makeZsmall` before every step), not those of the start of the cycle
  (potential bug 12 stays in the default path).
- The chains of the population are computed one after the other, each with
  the threads for its rows. Running members at the same time would need a
  per-simulation basic rate (the rate is read from the shared `Model` by
  data object, `DependentVariable::initialize`), not done.
- Pitfall found: `control_mcmc$adsGamma` with `adsGamma = NULL` (no list
  element) partially matched `adsGammaRandom`, so gamma was FALSE = 0;
  now `[["adsGamma", exact=TRUE]]` and internal names `adsGammaValue`,
  `adsRandomGamma`.

### 26.3 Test (`dev/verify/ads_rhat.R`, new)
rstan's R-hat (rank-normalized split R-hat) and `ess_bulk` on mu, eta and
diag(Sigma) of the main phase. rstan 2.32.7 in `dev/verify/lib_tools`
(not committed). Compares K independent runs of the usual algorithm (seeds
s+1..s+K) with one ADS run of K chains, fixed and random gamma. Model S: 6
groups of 25 actors (halves of s50, waves 1→2, 2→3, 1→3), random density,
reciprocity, transitive triplets, fixed egoX; K = 4, nwarm 10, nmain 150,
nrunMHBatches 10, nbrNodes 4; seeds 0, 100, 200:

| | max R-hat | ESS/min (min over params) | time |
|---|---|---|---|
| std (4 runs) | 1.128 / 1.098 / 1.127 | 13.1 / 19.2 / 12.3 | 115–118 s |
| ADS fixed gamma | 1.101 / 1.022 / 1.048 | 16.1 / 52.4 / 41.6 | 110–113 s |
| ADS random gamma | 1.067 / 1.056 / 1.048 | 27.8 / 27.1 / 30.7 | 113–116 s |

Main phase DE acceptance 0.22–0.29 (varying) and 0.20–0.26 (eta), gamma
factors 0.62–0.73 and 1.08–1.41. Posterior means agree between the three
within Monte Carlo error. One ADS run of K chains costs about as much as K
usual runs (the initialization is done once).
Conclusion: ADS gives lower R-hat and about 2–3× the effective sample size
per minute. Fixed against random gamma: mean ESS/min 36.7 against 28.5, but
fixed varied from 16 to 52, random from 27 to 31 and had the lower worst
R-hat; with 3 seeds this is not decisive. Default `adsGammaRandom = TRUE`
for robustness. nmain 150 is short: no method has all R-hat < 1.01.
Model B (5 actors) is too weakly identified for this (R-hat > 2 for all).
The test must use nmain >= nwarm + 5: otherwise `initializeBayes` assigns
`nmain` in the global environment (potential bug 13), which changed the
test script's own `nmain` between runs.

### 26.4 Verification
- `adsChains = 1`: `multi_baseline.R` IDENTICAL to `multi_dev_plain.rds`
  (C, D, E2 as before); `tests/multiSiena.R` matches its `.Rout.save`.
- `tools::checkRd` on `man/multi_siena.Rd`: clean.

### 26.5 Results of all chains stacked; ADS with prevBayes (user's request)
- **Stacked results** (`adsStack`, `R/multi_siena.r:577`, called at 1900):
  `ThinParameters`, `ThinPosteriorMu`, `ThinPosteriorEta`,
  `ThinPosteriorSigma`, `ThinBayesAcceptances` = warming iterations of
  chain 1, then the main phase of chain 1, 2, ..., K; `nmain` becomes K ×
  nmain (`adsNmainPerChain` keeps the per-chain number). So `z$theta`,
  print, summary, tests and extract functions (which use rows nwarm+1 to
  the last) are over all iterations of all chains. Before, only chain 1.
  `print.summary.sienaBayesFit` (`R/multiprint.r:340`) says how the main
  phase is made up. `storeAll` keeps chain 1 only.
- **prevBayes** (restriction removed; incidental rates and
  `priorRatesFromData < 0` are now checked on prevBayes, 1261-1270):
  - an earlier population's final states (`adsFinalStates`, new, 1900) are
    continued, with its gamma factors (`prevAds`, 1446);
  - further chains: final state of prevBayes + normal perturbation with the
    covariance matrix of its main-phase posterior draws (pooled over its
    chains if stacked), per group over the varying parameters, and for
    eta (1604-1630; `adsStart` takes these, 480);
  - the 3 cycles that warm up the SAOM chains are done for every chain;
  - after `improveMH` (newProposalFromPrev) all chains get its scale
    factors; without gamma factors to take over, gamma is adapted during
    5 cycles that are not stored (1718), then fixed;
  - an ADS prevBayes continued without ADS: its `ads*` results are dropped.
- **Test** `dev/verify/ads_prevbayes.R` (new): stacking (rows = those of each
  chain, posterior mean = mean over chains), print and summary; ADS→ADS
  (starts = final states, same gamma factors), usual→ADS (start distances
  0.96, 0.97, 0.37 posterior sd), ADS→usual. ALL OK.
- **Verification:** `multi_baseline.R` IDENTICAL to `multi_dev_plain.rds`, and
  to the build before this change for all runs including D (prevBayes).

### 26.6 ESS of ADS against K usual runs, per parameter
The ratios of 26.3 were the minimum over the parameters (the slowest one,
mostly mu of the rate). Per parameter, ESS(ADS)/ESS(4 usual runs) at equal
time, over 3 seeds: 0.5–3.4, median about 1.4. Largest gains for the slow
parameters (mu rate 1.2–3.2, eta 1.6–3.0, mu density up to 3.4); the
variances in Sigma, which mix well already, about 1. (The usual runs
started from the same initial estimate, which flatters their R-hat.)

### 26.7 Suggestions that change results (not done; random paths differ)
1. **Tune during warming instead of `improveMH`** (57% of the MCMC time is
   in `improveMH` cycles whose draws are thrown away): adapt the log scale
   factors per group and for eta by Robbins–Monro on the acceptance during
   prewarming and warming (as the gamma factors), fixed in the main phase.
2. **Proposal covariances from the warming draws** (Haario et al.):
   `proposalCov[[i]] = 2.38^2/d × cov(warming draws of group i)`, as
   `newProposalFromPrev` does already for prevBayes. The start covariances
   (groupwise method of moments estimates) ignore the shrinkage and are 1 to
   4.6 posterior sd wide (26.2).
3. **Joint shift of mu and all theta_j** (interweaving / non-centred step):
   propose theta_j + d for all j and mu + d, accept on the likelihoods.
   mu of the rate mixes worst everywhere (lowest ESS); for small groups
   theta_j and mu are strongly dependent, which this step resolves.
4. **Cholesky instead of `mvrnorm` (eigen)** for the proposals: no sign flips
   of eigenvectors from last-bit differences (25.5), so paths would agree
   across platforms and builds; also cheaper.
5. **Rates on the log scale** with the Jacobian, instead of the truncation at
   0.01 (not a symmetric MH step, as the comment in
   `sampleVaryingParameters` says).
6. **Potential bug 12** (chains use the parameters of the start of the cycle)
   in the usual path: ADS already uses the current ones.
7. **ADS chains in parallel**: a basic rate per simulation in C++ (now read
   from the shared Model per data object), so the rows of all chains run
   in one threaded call; K times as many rows also evens out the load.
8. **Thinning**: choose the ML MH steps per batch (`mult`) and
   `nrunMHBatches` by ESS per second rather than fixed values.

## Step 27 — multi_siena: the suggestions of 26.7 (user's request; results change within MCMC error)

Fallback before this step: branch `robert-checkpoint-ads` (= `1678ec3`, the
Step 26 commit) and its build `dev/verify/lib_checkpoint`. All changes are in
`R/multi_siena.r` unless another file is named. The random-number paths
differ from Step 26, so results agree within Monte Carlo error only (the
user's tolerance for MCMC).

### 27.1 Scale factors tuned during prewarming and warming, not by `improveMH` (item 1)
- `adaptScaleFactors` (1161), called in every iteration of `cycleIteration`
  (after the shift, about line 412) while `adaptScales` (1556; TRUE from 1664
  to 1902): Robbins–Monro on the log scale, factor × exp(gain × (acceptance
  probability − `targetMHProb`)), gain 1/(n+1)^0.6, n = `z$adaptSteps`,
  bounded to [1e-6, 1e3]; for every group (`scaleFactors`), for eta
  (`scaleFactorEta`) and for the shift (`scaleFactorShift`). The acceptance
  probabilities are those of the current proposals (`z$accProbVarying`,
  `z$accProbEta`, `z$accProbShift`), as `improveMH` uses them.
- `set_algorithm_mcmc` default `nImproveMH = 0` (was 100; `R/set_mcmc.r:14`):
  `improveMH` runs only if `nImproveMH > 0` (1754, 1896, 2062), and then its
  scale factors are used, as before. Reason: 57% of the MCMC time was in
  `improveMH` cycles whose draws are discarded.
- Fixed in the main phase (`adaptScales <- FALSE`, 1902).
- prevBayes: 5 unstored adaptation cycles if `nImproveMH <= 0` (2074–2105).
- `sampleVaryingParameters` sets `z$accProbVarying` only for the full step,
  not for the extra rate-only steps of `nSampRates` (960).

### 27.2 Proposal covariances from the warming draws (item 2; Haario et al. 2001)
- `collectDraws` (1193): during the first half of the warming phase
  (`halfWarm`, 1855) sums and cross products of the draws, in the proposal
  coordinates (log rates), per group and for eta, **by member** of an ADS
  population.
- `updateProposalCov` (1242) at the middle of warming: covariance pooled
  within the members (the members start apart; pooling all draws let the
  between-chain spread inflate the proposals: ADS ESS/min of mu rate fell to
  12.8, with the within-chain version 31.0), shrunk towards the previous
  matrix with weight n0 = 2(d+1); scale factors restart at 2.38²/d,
  `adaptSteps` to 0; copied to all members. The second half of warming
  adapts the scale factors to the new matrices.

### 27.3 Joint shift of mu and all theta_j (item 3)
- `sampleShift` (1094), called in `cycleIteration` when `shiftPossible()`
  (1079: random effects, > 1 group, no incidental rates, `priorRatesFromData
  >= 0`): d ~ N(0, `scaleFactorShift` × SigmaTemp / nGroup); theta_j + d for
  all groups and mu + d. theta_j − mu is unchanged, so the prior of theta_j
  given mu, Sigma cancels; the acceptance has the likelihoods of all groups
  and the kappa prior of mu. Proposals with a rate ≤ 0 are rejected. Counts
  in `z$shiftProposals`, `z$shiftAccepts`.
- Reason: mu of the rate mixed worst (lowest ESS everywhere); for small
  groups theta_j and mu are strongly dependent.

### 27.4 Cholesky draws (item 4)
- `cholSafe` (3512; ridge on failure) and `rmvnormChol` (3532); factors
  computed once per change of the proposal matrices (`setProposalChol`, 1323)
  and used in `sampleVaryingParameters`, `sampleConstantParameters`,
  `adsStart`, `adsStepMember`. No more `mvrnorm` (eigen): no sign flips of
  eigenvectors from last-bit differences (25.5), and cheaper.

### 27.5 Rates on the log scale (item 5)
- The random walk for the basic rates is on log(rate) with the Jacobian
  sum(d[rates]) in the acceptance (`rateMaskOf` 1050, `moveCoordinates` 1063,
  `toProposalScale` 1071). Removed: `trafo`/`antitrafo` and the truncation at
  0.01, which made the step non-symmetric (as its own comment said).
- `proposalToLogRates` (1333): the existing proposal covariances (for the
  rates) to the log scale by the delta method, once (`z$proposalLogRates`);
  `initProposals` (1308) at the start (1662) and for prevBayes (1953); the ADS
  prevBayes covariances are computed on log rates.
- **Potential bug 17, fixed by this rewrite:** with `nSampRates >= 1` the
  rate-only step (`onlyRates`) returned `tmp` with the current values of the
  non-rate parameters instead of zero change, so these were doubled in the
  proposal (theta + theta). Now the change outside the proposed coordinates
  is zero. Only affects `nSampRates >= 1` (default 0).

### 27.6 Potential bug 12 fixed (item 6; user's request)
- `cycleIteration` (348): `zsmall$thetaMat <<- z$thetaMat` before every
  `bayesChainSteps`, so the SAOM chains are simulated with the current
  parameters, not those of the start of the cycle.

### 27.7 ADS chains in one threaded call (item 7)
- C++: `EpochSimulation::basicRateParameter` / `overrideBasicRate`
  (`src/model/EpochSimulation.h:111-114, 206-208`,
  `src/model/EpochSimulation.cpp:997-1014`): a simulation can have its own
  basic rates; `DependentVariable::initialize`
  (`src/model/variables/DependentVariable.cpp:632-634`) reads them through
  the simulation (else the Model's, as before).
- `buildBayesRows` (`src/siena07models.cpp:421`): every row's simulation
  keeps the rates of its own parameters (473); an optional third column of
  CALLGRID (member, 1-based) with THETAMAT stacked member by member
  (`BayesRow::member`, 389; `bayesMemberCount`, 401; `bayesChainIndex`
  takes the row, 502). `bayesChainSteps` (1691) and `bayesLoglik` (1814)
  pass it on.
- R: `bayesChainStepsAll` (3465); `MCMCcycleADS` (688) makes one call for the
  chains of all members per iteration and gives each member its rows
  (`cycleIteration(..., ans=)`). Before: one call per member, and only
  nGroup × nPeriods rows for the threads.
- Note: header changes need `R CMD INSTALL --preclean` (stale objects gave
  an access violation).
- Test `dev/verify/ads_stacked_check.R` (new): in a patched copy of
  `multi_siena`, at every iteration the log likelihoods of all members by the
  stacked call equal those member by member: 144 comparisons, max difference
  0 (1 and 4 threads).

### 27.8 Thinning (item 8)
No change of defaults. `nrunMHBatches` only thins what is stored, so it
cannot raise ESS per unit of computing; the knob is `mult` (ML MH steps per
parameter update). ESS per minute, mean over 3 seeds (model S, dev):

| | mu rate | median | time | max R-hat |
|---|---|---|---|---|
| std, mult 2 | 9.3 | 98 | 109 s | 1.21 |
| std, mult 5 (default) | 21.9 | 88 | 185 s | 1.05 |
| std, mult 10 | 12.9 | 56 | 256 s | 1.06 |
| ADS, mult 5 (default) | 31.1 | 107 | 155 s | 1.04 |
| ADS, mult 10 | 22.3 | 78 | 251 s | 1.04 |

mult 2 helps the variances of Sigma but the rate (the slowest parameter)
mixes much worse and R-hat is poor; mult 10 is worse throughout.

### 27.9 Documentation, tests
- `man/multi_siena.Rd`: `nImproveMH = 0` default and its meaning; the
  adaptation, the warming covariances, log rates, the shift (Details); ADS
  starts after prewarming, all chains in one call; reference Haario et al.
  (2001).
- `dev/verify/ads_rhat.R`: environment variables `ADS_NIMPROVE`,
  `ADS_METHODS`, `ADS_BATCHES`, `ADS_MULT`; the original multiSiena library
  as `<lib1;lib2>`; returns posterior sd; acceptance of the usual runs.
- `dev/verify/final_benchmark.R` (new): original (multiSiena 1.2.40,
  serial), this branch serial, checkpoint and this branch with threads; std
  and ADS; speed, ESS, R-hat, agreement of posterior means.
- `tests/multiSiena.Rout.save` regenerated (results change within MCMC
  error; the test sets `nImproveMH`, so `improveMH` output remains).
- Verification with the final build: `ads_prevbayes.R` ALL OK (4 threads);
  `ads_stacked_check.R` OK (144 comparisons, difference 0);
  `multi_baseline.R` runs A-E all complete (results differ from Step 26, as
  expected); `tests/multiSiena.R` runs without error.

### 27.10 Evaluation against the checkpoint (model S, nmain 150, 3 seeds, 4 threads, 6 runs at once)
ESS per minute, mean over seeds (mu rate = slowest parameter; median over
the 9 parameters mu, eta, variances of Sigma):

| | mu rate | median | max R-hat | time |
|---|---|---|---|---|
| checkpoint std (4 runs) | 6.7 | 28.9 | 1.08–1.23 | 286 s |
| new std (4 runs) | 21.9 | 72.2 | 1.03–1.08 | 184 s |
| checkpoint ADS (K = 4) | 17.6 | 83.0 | 1.02–1.11 | 174 s |
| new ADS (K = 4) | 31.0 | 97.9 | 1.03–1.05 | 155 s* |

(*different load on the machine for that round.) Acceptance in the main
phase on target: groups 0.24, eta 0.25–0.28, shift 0.23–0.25 (checkpoint:
eta about 0.5). Posterior means agree within MC error.

### 27.11 Final benchmark against the original (`dev/verify/final_benchmark.R`, `final_benchmark.rds`)
Model S, nmain 150 per chain, seeds 0, 10, 20, 4 threads, all configurations
run at once on 24 cores (so they shared the same load; 32.8 min in total).
"std" = 4 independent runs of the usual algorithm together, "ads" = one run
with K = 4 chains. Means over the seeds:

| configuration | threads | time (min) | max R-hat | # R-hat > 1.01 | min ESS | median ESS | min ESS/min | median ESS/min |
|---|---|---|---|---|---|---|---|---|
| original (multiSiena 1.2.40), std | 1 | 32.3 | 1.12 | 5.0 | 32 | 254 | 1.0 | 7.9 |
| this branch, std | 1 | 14.4 | 1.05 | 3.3 | 76 | 309 | 5.3 | 21.6 |
| checkpoint (Step 26), std | 4 | 7.3 | 1.07 | 5.7 | 60 | 212 | 8.1 | 29.4 |
| checkpoint (Step 26), ads | 4 | 6.8 | 1.04 | 3.3 | 101 | 392 | 15.3 | 59.5 |
| this branch, std | 4 | 5.8 | 1.04 | 2.3 | 104 | 330 | 18.2 | 57.8 |
| this branch, ads | 4 | 6.0 | 1.02 | 3.3 | 142 | 405 | 25.0 | 68.0 |

Gains (time = factor faster; ESS per minute = factor more):

| comparison | time | min ESS/min | median ESS/min | max R-hat |
|---|---|---|---|---|
| this branch serial vs original | ×2.25 | ×5.3 | ×2.7 | 1.121 → 1.054 |
| this branch std, 4 threads vs original | ×5.6 | ×18.2 | ×7.4 | 1.121 → 1.041 |
| this branch ads, 4 threads vs original | ×5.4 | ×25.0 | ×8.7 | 1.121 → 1.024 |
| this branch std vs checkpoint std | ×1.26 | ×2.2 | ×2.0 | 1.069 → 1.041 |
| this branch ads vs checkpoint ads | ×1.14 | ×1.6 | ×1.1 | 1.037 → 1.024 |
| this branch ads vs this branch std | ×0.97 | ×1.4 | ×1.2 | 1.041 → 1.024 |

Posterior means (mu, eta, variances of Sigma), pooled over seeds and
methods, against the original in units of the Monte Carlo standard error:
max |difference| 2.19 (this branch serial), 1.70 (checkpoint), 1.84 (this
branch with threads), over 9 parameters each; at most 0.18 posterior sd.
All within Monte Carlo error.

## Step 28 — multi_siena: groups with different numbers of periods (latent rates); potential bug 18 fixed (user's request)

Before, `multi_siena` stopped with "Not all groups have the same number of
periods." Now the groupwise parameter vector (with expected value mu and
covariance Sigma) has the rates of the largest number of periods; period k
of a group is matched to period k of the others. For a group with fewer
periods, the rates of its missing periods are latent: drawn by Gibbs from
their conditional normal given the group's other parameters, mu and Sigma.
They have no likelihood, so integrating them out gives exactly the model in
which these periods do not exist: the posterior of all other parameters is
unchanged, the latent values only add Monte Carlo noise. Data in which all
groups have one period give identical results (test 1 below); data in which
all groups have the same number P >= 2 of periods change through the bug 18
fix only.

### 28.1 Design (`R/multi_siena.r`)
- Reference group (`z$refGroup`): the first group with the most rates
  (`initializeBayes`, 2788-2797). Its effect names are used for the output
  (`effects0Ref`, 3142-3150). `z$p1`, `TruNumPars`, `vec1` use it instead of
  group 1.
- `z$groupSlots[[g]]` (3207): for each element of the reference vector, the
  `thetaMat` column of group g, or NA for a missing period; rates matched by
  dependent variable and period (`paste(name, period)`), others shared.
  `z$anyLatent` (3215).
- `z$latent` (3431-3435): nGroup × length of the reference vector, NA except
  at the missing slots; started at the mean over the groups that have the
  slot.
- New helpers (3683-3740): `bayesRefGroup`, `bayesGroupSlots` (the group's
  columns: `groupSlots` or, if absent, the non-NA columns as before),
  `bayesGroupParameters` (the full groupwise vectors: observed slots from
  `thetaMat`, missing slots from `latent`), `bayesRateMap` (the group's rate
  columns paired with the rate slots: by name and period when `anyLatent`,
  otherwise the old pairing, see potential bug 19).
- `sampleLatent` (1508; called after `sampleMuSigma`, 424): conditional
  normal draw with `cholSafe` / `rmvnormChol`, for the varying parameters
  (`varyingSelection`, 1496: `varyingGeneralParametersInGroup` if
  `priorRatesFromData < 0`, else `randomParametersInGroup`).
- The prior terms use the full vectors: `sampleVaryingParameters` (938,
  944), `adsStepMember` (781). With `onlyRates`, the restricted proposal is
  mapped to the group's own coordinates (913-917).
- `sampleShift` (1106-1166): the shift moves observed slots in `thetaMat`
  and missing slots in `latent` (`latentNew`), accepted together.
- Storage: `ThinParameters` and the ADS copies take `thetaMat[group,
  bayesGroupSlots(z, group)]` (105, 141), so a missing period is NA;
  `latent` is part of the ADS chain state (`adsFields`, 474).
- prevBayes: the group covariances (2040) and `newProposalFromPrev` (2075)
  use the slots.
- `initializeBayes`: the stop for unequal periods is removed;
  `rateParameters` (2818) has one row per reference rate, NA where a group
  lacks the period; the incidental-rates check uses `groupObservations`
  (2811, 2853); the distance check (2445-2456) and the
  uponly / downonly / allowOnly check (2608-2613) work with different
  numbers of periods (long format; `unlist` instead of `sapply`, which gave
  a list and failed). For equal periods both checks decide as before (the
  listing of variables with few changes is ordered by variable, then group,
  as before).
- `priorRatesFromData = 2` with NA rates: falls back to 1 with a warning
  (3294); the robust estimator needs complete rows. `= 1` with NA: means
  over the groups that have the period, pairwise covariances (NA diagonal →
  mean of the others, NA off-diagonal → 0) (3341). Without NA the
  computation is unchanged (3351).
- Starting values: the truncation of the rates (3365-3385) pairs by
  `bayesRateMap` when `anyLatent`, else as before; the starting mu is the
  mean of the full vectors (3446).
- `averageTheta` (1545) uses `bayesRateMap`.

### 28.2 Potential bug 18 fixed
`sampleMuSigma` (1431) now takes `Thetas <- t(bayesGroupParameters(z))
[varyingSelection(), ]`: one column per group, its parameters in the order
of the groupwise vector. Before, the non-NA values of `thetaMat` were read
column by column into blocks of nGroup, which mixed groups and periods of
the rates when the groups had 2 or more periods. Same for the starting mu
(3446). With one period per group both give the same matrix, so those
results are identical.

### 28.3 Other files
- `R/sienaprint.r` (913, 973, 1059): `averageTheta.last`, `sdTheta.last`,
  `credValues` pair the rates with `bayesRateMap`.
- `R/bayesTest.r` (71, 276-278, 318, 498): rate positions of the reference
  group; `extract_posteriorMeans` reads the group's slots, so a missing
  period is NA.
- `R/multiGOF.r` (59): keeps the non-NA slots of a group with fewer periods.
- `man/multi_siena.Rd`: Details paragraph on different numbers of periods
  and latent rates; `priorRatesFromData = 2` falls back to 1.

### 28.4 Verification
- Test 1, one period per group (`multi_baseline.R`, runs A-E including
  prevBayes): all results identical to Step 27; only the estimation date in
  the LaTeX table differs.
- `dev/verify/multi_periods.R` (new): 6 groups of 25 actors, 3 with 2
  periods and 3 with 1; network only, and network + behaviour (2 dependent
  variables). Checks: reference group and `p1`; `ThinParameters` NA exactly
  at the missing periods; latent rates finite and only there; mu of the
  period-2 rate in the range of the groups' rates; print, summary
  (`allGroups`), `extract_posteriorMeans`, `shortBayesResults`,
  `test_parameter`, `simulate` for groups with 2 and 1 periods; ADS (K = 4)
  and prevBayes; every group's rate slot points to its own rate of the same
  variable and period; all groups with 2 periods (bug 18 path): mu of each
  rate close to the mean of the groups' rates of that period. ALL OK with 1
  and 2 threads.
- `ads_prevbayes.R` ALL OK, `ads_stacked_check.R` OK (144 comparisons,
  difference 0), both with 2 threads; `tests/multiSiena.R` output identical
  to `tests/multiSiena.Rout.save` except the timing.

## Step 29 — multi_siena: potential bug 19 fixed; a read of all Bayesian functions; profile (user's request)

### 29.1 Potential bug 19 fixed (`R/multi_siena.r`)
- `bayesRateMap` (3726-3739) always pairs a group's rate columns with the
  slots of the groupwise vector by dependent variable and period
  (`groupSlots`); objects from before Step 28 (no `groupSlots`, equal
  periods) use the rate columns in column order, which is the slot order.
  `averageTheta`, `averageTheta.last`, `sdTheta.last` and `credValues`
  (print, summary, `extract_posteriorMeans`) use it.
- The truncation of the starting rates (3380-3390) uses it for all data.
  Before, `pmin(thetaMat[, basicRate], rateBound)` recycled the bounds over
  all groups' rate columns of the matrix, and then the loop paired them by
  `ratePositions` (period-major).
- With `incidentalBasicRates`, the averaged rates (2309-2314) are paired the
  same way.
- One dependent variable, or one period: identical to before.

### 29.2 Read of all Bayesian functions (`multi_siena.r`, `multiprint.r`, `sienaprint.r` Bayes helpers, `bayesTest.r`, `sienatable.r`)
Fixed (no change of results where the code worked; potential bugs 20-24):
summary with `priorSigEta`; `priorSigEta` with one non-varying effect;
`multi_glue` with data-dependent rate priors, and it now keeps the Step 28
fields (`refGroup`, `groupSlots`, `anyLatent`, `latent`, `TruNumParsPlus`;
it stops if the two objects have different groups or periods, 4075);
`getNames`; the `priorMu` length check and the prior positions when group 1
or 2 is not the reference group. The final ADS states keep the latent rates
(2368), so prevBayes continues them (before, member 1's were used; they are
redrawn in the next iteration anyway).
Noted, not changed: potential bugs 13 and 14 (still there);
`z$priorMu[z$ratesInVarying] <- 2` (2911) runs before `ratesInVarying` is
defined and does nothing (the rate priors are set later from the data, or
from `priorMu`); `(!is.null(z1$anyPriorEta)) & (!is.null(z1$anyPriorEta))`
in `multi_glue` tests z1 twice (harmless); the differential evolution step
uses the dimension of group 1 for gamma (a tuning factor, adapted).

### 29.3 Profile (where improvements could still come from)
Windows `Rprof` counts in steps of the 15.6 ms timer, so only the
proportions are meaningful.
- `siena` MoM, s50 network + behaviour: 92% in C++ (`.Call`), R < 2%.
- `siena` ML, s50 network: 99% in C++.
- `multi_siena`, model S serial: chain MH steps (C++) 72%, log
  likelihoods (C++) 13%, `initializeBayes` 7% (short run), all R code of
  the MCMC about 7% (prior densities 2%, `eigen` in `correctMatrix` 1%,
  `tapply` of the MH counts 1%).
The C++ paths were optimized in Steps 4-22 and 25-27; Step 26.1 found no
further gains in the ML chain steps that keep results. The one identical-
result gain left: the log likelihood at the end of the chain steps in the
same call, which saves 1 of 4 log likelihood calls per iteration (about
3%). Not done: too small for the extra C++.

### 29.4 Verification
- `dev/verify/multi_periods.R`: new section 5 (network + behaviour, equal
  periods: every rate column of print / summary has the posterior of the
  same variable and period of its group; fails with Step 28, as it
  should) and section 6 (groups 1 and 2 with fewer periods than the
  reference group 3, `priorMu` and `priorSigEta` given, ADS, ADS continued
  with prevBayes, `multi_glue`; fails with Step 28). ALL OK with 1 and 2
  threads.
- Final run with the installed build (`dev/verify/lib_dev`): `multi_baseline.R`
  (one period per group, runs A-E with print, summary, tests, prevBayes)
  identical to Step 27 except the estimation date in the LaTeX table;
  `ads_prevbayes.R` ALL OK and `ads_stacked_check.R` OK (144 comparisons,
  difference 0), 2 threads; `tests/multiSiena.R` identical to the saved output
  except the timing. The final benchmark (27.11) therefore holds for this
  build (results for one period per group are unchanged).

## Step 30 — benchmark: the original package with `nbrNodes` (no change to the package)

### 30.1 Why
The benchmark of B.2 / 20.3 compared the new code with `nbrNodes = 4`
against the original **serial** run, which mixes the faster code with the
extra cores. Here the original runs with the same `nbrNodes` (its PSOCK
cluster).

### 30.2 Script (`dev/verify/bench_s50.R`)
New optional fifth argument `models` (comma-separated subset of
`net,netbeh,ml`; default all three), so the MoM and ML models can be run
with different `nbrNodes`. Without it the script runs as before.

### 30.3 Results (3 reps, seeds 1001-1003, run one after the other, machine otherwise without R jobs; mean elapsed s)

| model | nbrNodes | original 1.6.14 (PSOCK) | current (threads) | factor |
|---|---|---|---|---|
| net | 4 | 3.02 (3.05, 3.01, 3.00) | 0.89 (0.95, 0.90, 0.83) | x3.4 |
| netbeh | 4 | 8.03 (8.36, 7.28, 8.44) | 3.16 (2.85, 2.94, 3.70) | x2.5 |
| ml | 2 | 235.7 (233.7, 228.1, 245.3) | 86.6 (88.3, 86.0, 85.4) | x2.7 |
| ml | 4 | stops ("Not enough observations to use the nodes", 1.6.14 `robmon.r:94`) | 74.2 (75.8, 74.9, 71.9) | |

- Gain of `nbrNodes` over the same version's serial time (B.2): original
  net x1.5, netbeh x1.6, ML (2 nodes) x1.7; current net x2.2, netbeh x1.5,
  ML (2 nodes) x1.8.
- With 4 nodes the current phase 2 runs about twice as many simulations as
  the original's (Step 10.3: lengths / g = 2 instead of / 4), so the
  factors at equal cores are for more phase 2 work.
- theta agree within Monte Carlo error: differences of the 3-rep means at
  most 0.03 (MoM) and 0.14 (ML rates, se about 0.7; other ML parameters
  at most 0.03). Current ML with 2 and 4 nodes gives identical theta (the
  periods run in threads in phases 1-2; nodes add phase 3 chains only).
- tconv.max: original 0.07-0.14 (MoM), 0.12-0.34 (ML); current 0.06-0.21
  (MoM), 0.25-0.51 (ML). ML tconv.max is high in both versions.
- `dev/STATE_robert.md` section 1.1 shows these as equal-core
  comparisons.

## Step 31 — all options in threads with `nbrNodes`; dead `byGroup` / `onlyLoglik` code removed

### 31.1 Why
Until now some options sent `nbrNodes` back to a PSOCK cluster (method of
moments: finite differences, `returnChains`, change contributions, the chain
store) or ran serially through `mlPeriod` (ML: `returnChains`, `lrt`,
`phase2imp` and the chain store; importance sampling: `getLikelihoods`;
multi_siena: `storeScores`). There was no reason for that: the threaded entry
points only lacked the outputs. The `byGroup` / `onlyLoglik` branches of
`maxlikec` were used by no code (multiSiena's MCMC now has its own entry
points, Step 25).

### 31.2 C++
- `EpochSimulation::releaseChain()` (`src/model/EpochSimulation.cpp:722`,
  declared in the header): hands the simulation's chain, with the
  probabilities and change contributions of its ministeps, to the caller
  and gives the simulation a new empty chain. A copy (`Chain::copyChain`)
  does not keep those, so the threads take the chain itself and the R
  objects are made from it on R's thread afterwards.
- `parseActorStatisticEffects` (`src/siena07internals.cpp:1686`): the
  effects whose actor statistics `getActorStatistics` returns, read once on
  R's thread; `getActorStatistics` (1668) now uses it (same effects, same
  order).
- `forwardModelThreaded` (`src/siena07models.cpp:974`; 16 arguments, was 8):
  - `SEEDS` / `RETURNSEEDS`: the seed of every task (simulation, group,
    period) is returned as two 32-bit halves; given back in `SEEDS`, the
    simulations repeat with the same random numbers and nothing is drawn
    from R's generator. This is what finite differences need.
  - `RETURNCHAINS` (+ `RETURNDATAFRAME`), `RETURNLOGLIK`,
    `RETURNACTORSTATISTICS`, `RETURNCHANGECONTRIBUTIONS`, `ADDCHAINTOSTORE`,
    as in `forwardModel`, with the same model flags (`needChain`,
    `needChangeContributions`).
  - In the threads: the log likelihood (`simpleRates`, then
    `calculateLikelihood`, as `forwardModel`), the actor statistics
    (`State` + `StatisticCalculator` with the parsed effects, copied into
    vectors), and the chain is released when it is needed.
  - On R's thread afterwards, in the order of the simulations, groups and
    periods: `getChainList` / `getChainDFPlus`, `getChangeContributionsList`,
    the actor statistics lists (`createRObjectAttributes`) and
    `Model::chainStore`; so the store gets the chains in the order of
    `forwardModel` called once per simulation.
  - Returns per simulation `list(fra, scores, ntim, sims, seeds, chains,
    logliks, changeContributions, actorStats)`.
- `mlPeriod` (1305): the argument `ONLYLOGLIK` and its branch (no scores,
  a 5-element result) are removed (13 arguments).
- `mlChainsThreaded` (1561; 16 arguments, was 12): `RETURNLOGLIK` (computed
  in the thread after the MH steps and before `finishMLChain`, as
  `mlPeriod`), `RETURNCHAINS` (+ `RETURNDATAFRAME`; the released chain of
  every iteration and row) and `ADDCHAINTOSTORE` (as `mlPeriod`: nothing is
  removed from the store; the K chains start from copies, and at the end the
  chain of every iteration is appended in the order of the iterations, so
  the last stored chains belong to the last iterations, as serially; with
  nsims >= K the last K are the current states of the K chains, from which
  the next call continues). Results 7 and 8: log likelihoods and chains.
- `bayesLoglik` (2059; 8 arguments, was 7): `GETSCORES`. With it the result
  is `list(logliks, scores)`, the scores (parameters x rows) computed as
  `getChainProbabilities` computes them (`computeMLScores`, needScores).
- `chainLoglikThreaded` (2292, new, 8 arguments): `getChainProbabilities`
  for all rows of the call grid and all stored-chain indices in one call,
  in threads. No random numbers are used, so the result is that of the
  serial calls.
- `src/init.cpp`: the counts 16, 13, 16, 8 and the new entry point;
  `src/siena07models.h`: the prototypes.

### 31.3 R
- `simstatsThreadable` (`R/simstatsc.r:193`): only the parallel testing
  seed (`randomseed2`) and a cluster exclude the threads now.
- `simstats0cThreaded` (203): passes all options of `simstats0c` from z, and
  `returnLoglik`, `seeds`, `fromFiniteDiff`; returns the `simstats0c` list,
  with the seeds as element 7 (class `"sienaThreadSeeds"`) when
  `z$FinDiff.method` (not in phase 2, as before).
- `simstatsNodes` (243): `returnLoglik` passed on.
- `FiniteDifferences` (`R/phase1.r:527`): with seeds of class
  `"sienaThreadSeeds"` the int simulations of each parameter are one
  threaded call with those seeds (before: one serial `simstats0c` per
  simulation).
- `sienaNodesAsThreads` / `sienaMLNodesAsThreads` (`R/robmon.r:459, 468`):
  only the FRAN (simstats0c / maxlikec) decides now.
- `doPhase1or3Iterations` (`R/phase3.r`): ML phase 3 in threads also with
  `lrt` (680, 813: the log likelihoods per iteration and `myfra` are
  recorded as in the serial branch); with several simulations per
  iteration the chains and change contributions are stored (943; this was
  commented out).
- `phase3.2` (`R/phase3.r:480`): **crash fixed** (in the original 1.6.14
  too): with `lrt = TRUE` every ML estimation stopped at the end of phase 3
  with `"clearStoredChains" not available for .Call()`, because the routine
  was called by its name as a string while `src/init.cpp` sets
  `R_forceSymbols`. It is now `.Call(C_clearStoredChains, ..., f$pModel, 0L,
  1L)` (the same arguments). Found by the check below. No results change: the
  call only empties the chain store after everything else is done.
- `maxlikec` (`R/maxlikec.r:13`): the arguments `byGroup` and `onlyLoglik`
  and their branches removed; `mlThreadable` (130) asks only for threads, no
  cluster and `int2 == 1`; `maxlikecThreaded` (140) returns the chains (as
  `maxlikec`: `list(list(chain))` for one row, else split by group) and log
  likelihoods, and stores the chains with `z$addChainToStore`; `doMLModel`
  (199) without `byGroup`, `thetaMat`, `onlyLoglik`.
- `getProbabilitiesFromC`: the aggregation is now
  `chainProbabilitiesByGroup` (328), also used by `getLikelihoods` (370),
  which with threads (`z$mlThreads` or `z$nodeThreads`, no cluster, one
  group) makes one `chainLoglikThreaded` call for all indices (392).
- `initializeFRAN`: arguments `byGroup` and `onlyLoglik`, and `z$byGroup`,
  removed; `multi_siena` no longer passes `onlyLoglik = TRUE` (2019, 3167).
- `multi_siena`: `bayesScores(z)` (3672) replaces the five
  `getProbabilitiesFromC(z, getScores = TRUE)[[2]]` (863, 1940, 2229, 2274,
  2335); it uses the last stored chain of every row, as
  `getProbabilitiesFromC` did, in threads with `nbrNodes`.
- `man/simstats0c.Rd`: `byGroup` and `onlyLoglik` removed.

### 31.4 Verification
**Serial paths unchanged** (HEAD = Step 30 against this step, both built
from source; scripts in `dev/verify/`):
- `run_examples.R`: 9 of 10 runs IDENTICAL. `x9_parallel_findiff`
  (finite differences with `nbrNodes = 2`) differs, as intended: its
  finite differences now run in threads instead of the PSOCK cluster;
  max |Δθ| 0.063, max |Δse| 0.2 (within Monte Carlo error).
- `ml_check.R`, `missing_check.R`, `effects_identity.R`: IDENTICAL (in
  `ml_check.R` only the recorded elapsed times differ).
- `multi_baseline.R`: every entry IDENTICAL (E2 stops with the same error
  in both, as in Step 24).

**The new threaded paths** (`dev/verify/threads_options.R`, new; s50 data;
all checks OK):
1. Finite differences (MoM, network + behaviour): 2855 threaded calls,
   deterministic for a given seed and `nbrNodes`. max |Δθ|/se against
   serial: serial with another seed 0.155, threads 2 0.093, threads 4
   0.204, PSOCK 2 0.191. Time: serial 36.1 s, threads 2 15.1 s, PSOCK 2
   25.9 s.
2. `returnChains` / `returnChangeContributions` (MoM): the same structure
   as serial (groups, periods, the kinds of ministeps and of
   change-contribution matrices, the attributes); 52 instead of 50 stored
   iterations, because the threads round phase 3 up to a multiple of their
   number (as since Step 10); mean ministeps of period 1: 364 serial, 340
   threads. `interpret_size_dynamics` works on the threaded change
   contributions.
3. ML `returnChains`, with and without `returnDataFrame`: 60 iterations and
   the same structure as serial.
4. ML `lrt` (n3 = 100): 100 log likelihoods with 1 and with 2 nodes; each
   equals the log likelihood recomputed from the stored chain
   (`getLikelihoods`), max difference 0; the threaded `getLikelihoods` is
   identical to the serial one. 21.2 s serial, 12.6 s with 2 nodes. This
   check found the crash of `lrt` (31.3): before the fix, ML with
   `lrt = TRUE` stopped at the end of phase 3, also serially and in the
   original package.
5. `phase2imp` (n3 = 50): runs with 2 nodes; the threaded `getLikelihoods`
   is identical to the serial one. θ (serial / 2 nodes): 5.91 / 6.59,
   4.86 / 5.15, -2.66 / -2.61, 2.22 / 2.24, 0.71 / 0.65; the differences
   are at most 0.86 se of the threaded run (the serial se are partly NA in
   this short run).
6. `multi_siena` with `storeScores = TRUE`, 1 and 2 nodes: the 30
   `bayesScores` results are identical to
   `getProbabilitiesFromC(z, getScores = TRUE)[[2]]`. The 5-actor groups of
   this check hit potential bug 26 for many seeds (also before this step);
   the check uses seeds that do not.

## Step 32 — ML phases 1–2: the extra nodes run more chains per period, averaged (user's request; changes results with nbrNodes > periods)

### 32.1 Why
With `nbrNodes = k` ML ran one chain per group-period in phases 1 and 2
(Step 17), so with more nodes than periods (s50: 2 periods, k = 4) the
extra threads were idle until phase 3. The user asked that the extra nodes
also simulate periods with the same parameters, and that the results be
averaged with those of the "main" chain: more precise steps per iteration.
When every period gets at least two chains, phase 2 is shortened as for the
method of moments with that many simulations per step (user's choice:
"Shorten phase 2 but only when nbrNodes = 2x periods"; implemented as
"every period has >= 2 chains", that is k >= 2 x the number of periods).

### 32.2 Design
- **Chains per period:** `mlChainsPerRow(k, R)` (R = rows of the call grid,
  group-periods): NULL if k <= R (nothing changes); otherwise every row gets
  k %/% R chains and the k %% R remaining ones go to evenly spaced rows
  (fixed for the whole estimation, so every chain stays in equilibrium for
  its period; no random choice of periods, which would leave the chains of
  the other periods behind). Example: 10 periods, 12 nodes: rows 1 and 10
  get 2 chains.
- **What is averaged:** per iteration and row, the derivatives (`dff`, the
  information matrix of phase 1) over the row's chains, and in phase 2 also
  the scores. In phase 1 the scores stay those of chain 0, because phase 1's
  scores give the standardization and `sf.invcov` of phase 2 (they must have
  the variance of one chain). Phase 3 is not changed: its covariance of the
  scores enters the ML information (mean dff - cov sf), so averaging there
  would bias the standard errors; phase 3 already uses k chains (Step 17).
- **Phase 2 length:** if min(chains per row) = m >= 2, `nodeScaling(m)` =
  min(sqrt(m), 2) is used as for MoM (Step 10.3): gain x g, the minimum
  subphase lengths and the 200 extra iterations / g. With 4 nodes and 2
  periods g = sqrt(2). With 3 nodes and 2 periods (2 and 1 chains) the
  chains are averaged but phase 2 is not shortened.
- Not with `phase2imp`, which keeps the history of one chain per period, or
  with `addChainToStore` (`returnChains`, `lrt`) in phases 1–2.
- The extra chains start as copies of the stored chain of their period at
  the start of phase 1 and are stored with it; at the start of phase 3 the
  store is cut back to one chain per period (`mlTrimChains`), from which
  phase 3 makes its k chains as before.

### 32.3 Code
- `mlChainsThreaded` (`src/siena07models.cpp:1573`; 18 arguments, was 16):
  `CHAINSPERROW` (NULL or integer per row) and `AVERAGESCORES`. Header
  comment 1553-1563. Checks 1610-1632 (requires NCHAINS = 1, no INIT, no
  ADDCHAINTOSTORE). The row's chains: the last stored ones, filled up with
  copies (1665-1681). One task per (row, chain); the results are indexed by
  (iteration, row, chain); only chain 0 records counts, simulated values,
  log likelihood and the returned chain. The averaging after the threads:
  1827-1875. All chains of a row go back to the store in their order.
- `Model::clearChainStore` (`src/model/Model.cpp:781`): returns when `keep`
  >= the number of stored chains; before, `erase` got a negative count
  (undefined behaviour; not reached by the old callers).
- `src/init.cpp:94`, `src/siena07models.h:54`: 18 arguments.
- `R/maxlikec.r`: `maxlikec` (25) passes `z$mlChainsPerRow` in phases 1 and
  2 (not with `addChainToStore`) and `averageScores` in phase 2;
  `mlChainsPerRow` (144), `mlTrimChains` (163); `maxlikecThreaded` (186)
  passes the two arguments.
- `R/robmon.r:95-110`: sets `z$mlChainsPerRow` and, with m >= 2,
  `z$nodeScale`, `x$firstg` and `z$gain`. `AnnouncePhase` (`R/siena07.r:631,
  641`) already uses `z$nodeScale`; for ML it was NULL until now.
- `R/phase1.r:718` (`makeZsmall`): passes `mlChainsPerRow` to the finite
  difference / phase 1 copies of z.
- `R/phase3.r:34`: `mlTrimChains(z)` at the start of ML phase 3.

### 32.4 Verification
- **Unchanged where nothing is averaged** (Step 31 library against this
  one): `ml_check.R` (serial) IDENTICAL apart from the elapsed times;
  `bench_s50.R` ML with `nbrNodes = 2` (2 periods, one chain each): theta
  IDENTICAL.
- **4 nodes on s50** (2 chains per period, phase 2 shortened by sqrt(2); 5
  seeds, Step 31 against this step): mean theta 6.109 / 6.055, 5.077 /
  5.118, -2.660 / -2.660, 2.248 / 2.242, 0.701 / 0.703 (differences within
  Monte Carlo error, rate se about 0.7); across-seed sd 0.158 / 0.102,
  0.091 / 0.113, 0.005 / 0.011, 0.027 / 0.007, 0.005 / 0.011 (5 seeds do
  not separate these); tconv.max 0.08-0.42 / 0.19-0.35. Time: 386 s / 320 s
  (x1.2), alternating runs, both deterministic; the machine was about 5x
  slower than for the Step 30 table (Step 31 took 72 s there).
- **3 nodes** (2 and 1 chains, no shortening): runs (2 seeds).
- **Options with 4 nodes:** `returnChains` (60 iterations), `lrt` and
  `phase2imp` run to the end.
- **Two groups, 4 group-periods** (n3 = 60, nsub = 2): 6 nodes (chains
  2, 1, 1, 2) and 4 nodes (one chain each) both run; theta agrees (rates
  within 0.4, others within 0.03). A first version of this check renamed
  `depvars` after `sienaDataCreate` and crashed R, also with the original
  1.6.14 serially; built in the usual way, the original runs.