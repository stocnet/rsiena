# RSiena on branch `robert`: what is different from 1.6.14

This document describes the package as it is now compared with the
original (RSiena 1.6.14, base commit `2c36ea4`, and multiSiena 1.2.40).
`dev/CHANGES_robert.md` has the details of every change: the place in the
code, the reason, the effect on results and the checks. Line numbers here
refer to the current files.

Contents
1. Benchmarks (method of moments, ML, Bayes)
2. Changes that every SAOM estimation uses (the C++ simulation core)
3. Method of moments only
4. Maximum likelihood only
5. Bayesian estimation (`multi_siena`)
6. Bugs that were fixed
7. Bugs that are suggested but not fixed
8. What `dev/verify/bugs_repro.R` does, and how to read it
9. Upstream branches merged

---

## 1. Benchmarks

All times were measured on 6 December 2026 in one sequence of runs, the
original and the new code alternating, on the machine described in 1.4,
with the CPU speed recorded during every run. Times are elapsed (wall
clock) seconds or minutes.

### 1.1 Method of moments and maximum likelihood (`siena07`, s50 data, 3 waves)

These runs use the default `sienaAlgorithmCreate()` (nsub 4, n3 1000),
script `dev/verify/bench_s50.R`, 3 reps each (seeds 1001–1003). Times are
the mean of the 3 reps; the reps of a configuration differ by at most 4%.
The models are:
- MoM network: default effects + transTrip;
- MoM network + behaviour: also drink with egoX, altX, simX and avAlt;
- ML network: `maxlike = TRUE`.

The comparison is always at **the same number of cores**: the original
against the new code, serially and in parallel.

**Serial (one core, no `nbrNodes`):**

| model | original 1.6.14 | now | factor |
|---|---|---|---|
| MoM network | 4.23 | 1.93 | ×2.2 |
| MoM network + behaviour | 12.40 | 4.66 | ×2.7 |
| ML network | 390.6 | 153.7 | ×2.5 |

**Parallel (same `nbrNodes` for both versions):**
- the original uses a PSOCK cluster of `nbrNodes` R processes;
- the new code uses `nbrNodes` threads;
- ML uses `nbrNodes = 2`, because the original stops with "Not enough
  observations to use the nodes" unless `nbrNodes` < number of observations
  (3 for s50).

| model | `nbrNodes` | original 1.6.14 | now | factor |
|---|---|---|---|---|
| MoM network | 4 | 2.96 | 0.91 | ×3.3 |
| MoM network + behaviour | 4 | 8.22 | 2.80 | ×2.9 |
| ML network | 2 | 232.3 | 86.8 | ×2.7 |
| ML network | 4 | not possible | 61.2 (2 chains per period in phases 1–2, 4.3) | (×3.8 against the original with 2) |

**How much `nbrNodes` itself gains** (parallel time against the same
version's serial time):

| model | original | now |
|---|---|---|
| MoM network, 4 nodes | ×1.4 | ×2.1 |
| MoM network + behaviour, 4 nodes | ×1.5 | ×1.7 |
| ML, 2 nodes | ×1.7 | ×1.8 |
| ML, 4 nodes | not possible | ×2.5 |

- **Default (no `nbrNodes`):** results are bit-identical to 1.6.14 (same
  random numbers, same theta, se and `sf`); in this benchmark theta of
  every serial run equals the original's in all printed decimals. The one
  exception is the continuous-behaviour model (`fastExp`, 2.2), which
  differs in the last bits (at most 7e-12).
- **With `nbrNodes`:** results agree within Monte Carlo error (theta
  differences of the 3-rep means at most 0.03 for MoM, and 0.19 for the ML
  rates with se ≈ 0.7). The random numbers differ in each case.
- **The two versions do not do the same work in parallel.** With m nodes,
  each phase 2 step averages m simulations.
  - The original multiplies the gain by √m and divides the subphase lengths
    by m, so in total it runs about as many phase 2 simulations as a serial
    run. This rule did not converge for larger m (bug F6).
  - The new rule (g = min(√m, 2)) divides the lengths only by g, so with 4
    nodes it runs **twice** as many phase 2 simulations.

  So the new code is ×2.9–3.3 faster at equal cores while doing more phase
  2 work. Part of the gain is spent on that, which is why `nbrNodes = 4`
  gains only ×1.7 over its own serial run for network + behaviour.
- **ML with `nbrNodes`:** the periods run in threads. With more nodes than
  periods, the extra nodes run extra chains of the periods in phases 1–2,
  averaged per period, and with at least 2 chains for every period phase 2
  is shortened (4.3). On s50, 4 nodes take 61.2 s against 86.8 s with 2
  nodes (one chain per period), with theta within Monte Carlo error.
- **Against the original serial**, the new code with `nbrNodes = 4` is ×4.6
  (network), ×4.4 (network + behaviour) and ×6.4 (ML) faster. This mixes the
  faster code with the extra cores. The tables above separate the two.

### 1.2 Larger networks (serial, `dev/verify/bench_large.R`)

A synthetic network of 300 actors, 3 waves, nsub 1, n3 200; 3 reps each
(the same seed, so the reps differ only in time; they differ by at most
3%). Theta agrees with the original within 3e-15 and se within 6e-13.

| effects | original 1.6.14 | now | factor |
|---|---|---|---|
| 14 network + 2 behaviour effects | 50.3 | 9.1 | ×5.5 |
| + covariate degree effects (inPopX, outActX, egoXaltX, simRecipX) | 64.8 | 11.1 | ×5.9 |
| + covariate triad and distance-2 effects (transTripX, simXTransTrip, altDist2, totDist2, altXOutAct, sameXTransTrip, homXOutAct, sameXOutAct) | 137.0 | 15.6 | ×8.8 |

The gain grows with the size of the network and with the number of
effects, because most of it is in the effect calculations (section 2).

### 1.3 Bayesian estimation (`multi_siena`)

Model S: 6 groups of 25 actors, random density, reciprocity and transitive
triplets, fixed egoX. nmain 150 per chain, seeds 0, 10 and 20, all runs at
the same time on the same machine (at most 24 threads in use). "std" means
4 independent runs of the usual sampler; "ads" means one run with K = 4
ADS chains. Script `dev/verify/final_benchmark.R`. ESS is the effective
sample size (rstan `ess_bulk`); "min" is the slowest parameter, mostly mu
of the rate. Means over the 3 seeds.

| configuration | threads | time (min) | max R-hat | min ESS/min | median ESS/min |
|---|---|---|---|---|---|
| original (multiSiena 1.2.40) | 1 | 26.1 | 1.12 | 1.2 | 9.7 |
| now, std | 1 | 12.4 | 1.05 | 6.1 | 25.0 |
| now, std | 4 | 4.9 | 1.04 | 21.6 | 68.8 |
| now, ads | 4 | 4.8 | 1.02 | 31.6 | 85.0 |

- The original is serial in every row, because its `nbrNodes` stopped with
  an error (bug 9), so no equal-core parallel comparison exists. Equal cores
  is the serial row: ×2.1 in time, ×5.0 in min ESS/min. The 4-thread rows
  add the extra cores: ×5.4 in time, ×17 (std) and ×26 (ads) in min
  ESS/min.
- The posterior means of mu, eta and the variances of Sigma agree with the
  original within Monte Carlo error: at most 2.2 MC standard errors, and at
  most 0.18 posterior sd.
- The results are not identical to multiSiena 1.2.40, because the sampler
  is revised (5.4). With the original sampler the code computes the same
  Markov chain as multiSiena (5.2).
- The data have one period per group, for which the changes of 5.5 and 5.6
  change nothing.

### 1.4 Test machine and conditions

- ASUS TUF Gaming F16 laptop: Intel Core i7-14650HX (8 performance and 8
  efficiency cores, 24 threads; base clock 2.2 GHz, turbo up to 5.2 GHz),
  32 GB RAM, on mains power.
- Windows 11 Home, power plan "Turbo"; R 4.6.2 (ucrt), Rtools45 (gcc
  14.3.0), the package's own compiler flags (`-O2`); both versions built
  the same way. The original is RSiena 1.6.14 (commit `2c36ea4`) and
  multiSiena 1.2.40.
- Nothing else was running apart from the usual background programs.
- **CPU speed was measured** every 2 seconds during the runs (Windows
  counter `% Processor Performance`, weighted by the load of each logical
  core). A single busy core ran at about 5.1 GHz. Averaged over each run
  the clock of the busy cores was 3.1–4.4 GHz (s50), 2.7–3.6 GHz (larger
  networks) and 4.4 GHz (Bayes), with no difference between the original
  and the new code (the runs alternate).
- **Why this matters:** on the same machine in power-saving state (all
  cores held at about 1.5 GHz, work placed on the efficiency cores) the
  same runs took 1.5 to 7 times as long, by different amounts for
  different code, so ratios measured in that state are not meaningful. The
  numbers above were measured with the CPU at full speed; the first runs
  reproduce an earlier measurement (4 December) within 4%.
---

## 2. Changes that every SAOM estimation uses (C++ simulation core)

The method of moments, ML and Bayes all simulate through the same C++ code:
- `EpochSimulation` / `MLSimulation`;
- `NetworkVariable` / `BehaviorVariable`, which hold the effects;
- `StatisticCalculator`.

The changes below are inside this code, so all three methods use them. All
are bit-identical unless stated otherwise.

### 2.1 Errors and memory
- **Exception-safe entry points** (`src/init.cpp`, the `SafeCall` template):
  - about 240 `throw` statements in the C++ code were not caught at any
    `.Call` entry point; the package relied on a terminate handler that
    called `Rf_error`, which is undefined behaviour;
  - now every registered routine catches every exception, destroys its C++
    objects, and then raises a normal R error.
- **`throw` instead of `Rf_error`** deep in the simulation, so destructors
  run.
- **`std::unique_ptr`** for the simulation objects in the entry points, so
  nothing leaks on errors.
- **Memory and iterator fixes:**
  - a leak in `mlInitializeSubProcesses`;
  - an invalidated iterator in `deleteData`;
  - dead `STANDALONE` code removed (it would have had functions without a
    return value).
- **No R API calls from worker threads** (`setRThread` / `onRThread` in
  `src/utils/Utils.cpp`):
  - diagnostics that used `Rprintf` before throwing now put the text into
    the exception message;
  - diagnostics that only print do so only on R's thread.

### 2.2 Tie-flip probabilities: the main hot path
For every ministep the probability of each possible tie change is the
exponential of a sum over effects of theta × contribution.

- **Batched contributions** (`NetworkEffect::calculateContributions(alters,
  count, out)`):
  - The effects compute their contributions for all alters in one call
    (effect-major), instead of one virtual call per (effect, alter).
  - There are overrides for the frequently used effects: density, recip,
    inPop, outAct, altX, egoX, simX, transTrip, transRecTrip, cycle3,
    transTriads, the distance-2 and covariate-triad effects, and the generic
    functions (`ConfigurationTable::values()`).
  - Composite effects (`NetworkInteractionEffect`, `ConditionalFunction`)
    pass the batching on.
- **One template for the two-step path loops** (`src/network/TwoStepPaths.h`)
  replaces twelve copies of the same double loop.
- **`fastExp`** (`src/utils/FastMath.h`):
  - a faster exp for the logits;
  - normalisation by multiplying with the reciprocal of the total;
  - logits fused into one pass.
  - This is the one change that is **not bit-identical**: the continuous
    model differs by up to 7e-12, and other models are identical in the
    stored output.
- **Less work per ministep:**
  - `Network` range checks no longer build a `std::string` on the fast path;
  - `Cache` uses a map reference instead of a copy;
  - `permissibleChanges` invariants are moved out of the loop;
  - `Network::operator=` reuses its storage.
- **Contribution rows are stored only when they are read:** only for
  scores, derivatives or change contributions.

### 2.3 Behaviour and covariates
- **`NetworkDependentBehaviorEffect`** (avAlt, avSim, totSim, ... ): the
  per-ego alter statistics are memoised and computed only when needed. A
  behaviour ministep probability went from 35 µs to 0.66 µs.
- **Covariate access** is inline and cached.
- **The inPopX, outPopX, inActX and outActX family** uses tie sums kept per
  actor; `Network` records its last change, so those sums are updated rather
  than recomputed.
- **Ego parts** that were recomputed for every alter are computed once per
  ego.
- **Covariate triad effects** use per-ministep tables.

### 2.4 Scores, derivatives and statistics
- `accumulateScores` makes a single pass.
- Each derivative lookup did a full map copy; now it is a reference
  (`EpochSimulation::derivative`). `addDerivative` does one lookup instead
  of two.
- `evaluationStatistics` loops with ego outermost.
- `StatisticCalculator` no longer copies the network when there are no
  missing or structural ties, which is the usual case. The basic rate
  distance is counted (`symmetricDifferenceCount`) instead of building the
  difference network.
- `getStatistics` and `getScores` first parse the R effects list into C++
  structures (`parseStatisticSpecs` / `parseMLScoreSpecs`) and then compute
  without touching R objects. This is what makes the threads possible.

### 2.5 Two result-changing effect fixes
- avDeg and the sameXTransTrip family; see section 6.1.
- Models without these effects are unaffected.

### 2.6 Threads
- **Threads only with `nbrNodes`:** with `nbrNodes >= 2` (and
  `useCluster = TRUE` for `siena07`, which `siena()` sets itself) and no
  cluster in `cl`, the work runs in `nbrNodes` threads inside the R process.
  Without `nbrNodes` everything is serial, exactly as in 1.6.14. There are
  no new options or arguments.
- **A cluster given in `cl`** is used as before (PSOCK).
- **Every option runs in threads:** finite differences, chains, change
  contributions, actor statistics, log likelihoods, the chain store, `lrt`,
  `phase2imp` and importance sampling, and `storeScores` in `multi_siena`.
  Only the parallel-testing seed (`randomseed2`) and a FRAN other than
  `simstats0c` / `maxlikec` still use PSOCK.
- **Chains from threads:** a thread takes over the chain of its simulation
  (`EpochSimulation::releaseChain`), with the probabilities and change
  contributions of its ministeps. The R objects (chains, change
  contributions, actor statistics) are made from it on R's thread
  afterwards, and the chains are stored on the model in the serial order.
- **Random numbers:** each simulated period (task) gets its own xoshiro256++
  stream (`ThreadRandomStream`, `src/utils/Random.cpp`). The streams are
  seeded in task order from R's generator before the threads start, so a
  result depends on the seed and `nbrNodes`, not on thread scheduling.
- **Shared state made thread-safe:** the Log and Sqrt tables, and the
  Model's score and derivative flags, which are now per simulation
  (`EpochSimulation::needScores()`).
- **One thread pool** (`WorkerPool`, `src/siena07models.cpp`): it starts the
  threads, catches the first exception and rethrows it on R's thread. The
  MoM, ML and Bayes entry points all use it, together with shared helpers
  (`simulatePeriod`, `setUpMLSimulation`, `runMLSteps`, `finishMLChain`).

### 2.7 Other
- **Model type B:** an endless loop is now guarded (section 6.3).
- **Build hygiene:** the stale `src/Makevars.win` is untracked; `^dev$` is
  in `.Rbuildignore`.

---

## 3. Method of moments only

### 3.1 `nbrNodes` runs in threads
- Phases 1 and 3 (`simstatsNodes`, `R/simstatsc.r`): the `nbrNodes`
  simulations of an iteration run as threads (`forwardModelThreaded`), with
  one stream per simulated period.
- Phase 2: the `nbrNodes` simulations of each Robbins–Monro step run in
  threads and are averaged.
- `returnDeps` works from threads: the variables are copied into plain C++
  vectors and converted to R objects on R's thread.
- **Finite differences:** each simulation of an iteration returns the seeds
  of its periods, and for each parameter the same simulations are repeated
  in threads with those seeds (`FiniteDifferences`, `R/phase1.r:493`).
- **`returnChains`, `returnChangeContributions`, the chain store** also come
  from the threads. With several simulations per iteration the chains and
  change contributions of all of them are kept (`R/phase3.r`), so for
  example `sienaRIDynamics` works on a run with `nbrNodes`.

### 3.2 Phase 2 scaling with several simulations per step (changes results with `nbrNodes >= 2`)
- `nodeScaling()` (`R/siena07.r:973`) gives g = min(√nbrNodes, 2), stored
  once as `z$nodeScale`.
- The initial gain is multiplied by g, and the minimum subphase lengths and
  `n2maximum` are divided by g.
- The old rule (gain × √m, lengths ÷ m) did not converge with 16 nodes; see
  bug F6. This applies to PSOCK clusters as well.

### 3.3 Chunked PSOCK phase 3 (bit-identical)
- With a PSOCK cluster, each worker now runs up to 25 phase 3 simulations
  per `clusterCall` (`simstats0cChunk`) instead of one.
- On s50 with 4 nodes: 1066 round trips became 106, and phase 3 is 29%
  faster.
- Chunking is not used for finite differences, ML, `thetaFromFile`, `lrt` or
  phase 1.

### 3.4 `returnDeps = k`
- `returnDeps` also takes a whole number k: only k evenly spaced phase 3
  simulations (`ceiling(i * n3 / k)`) are kept. This works for both MoM and
  ML.
- Memory then grows with k instead of n3, for example to keep 1000
  simulations for `sienaGOF` from n3 = 5000.
- `TRUE`, `FALSE` and k ≥ n3 behave as before.
- All simulations still run as with `TRUE`; the others are dropped as their
  batch is consumed. Asking C++ for the variables of some iterations only
  would change the ML rate scores (bug 5a).
- Documented in `man/siena.Rd`.

---

## 4. Maximum likelihood only

### 4.1 Incremental chain state (bit-identical)
- Each Metropolis–Hastings step evaluates the probability of a ministep in
  the state just before it (`setStateBefore`).
- That state used to be rebuilt from the start of the chain. Now an undo
  log and change tracking on the chain move it incrementally.
- The logits of the alters are stored contiguously.

### 4.2 Probability of one alter only (bit-identical)
- In the MH steps, `NetworkVariable::probability` needs only the probability
  of the ministep's own alter, and no scores or derivatives.
- `calculateTieFlipProbabilities(onlyAlter)` now normalises only that entry.
  It uses the same total, so the result is the same.
- Not used for settings models, or when scores or derivatives are needed.

### 4.3 Periods and chains in threads
These apply only with `nbrNodes >= 2`; otherwise ML is serial as in 1.6.14.
- **Phases 1–3:** every iteration goes through `mlChainsThreaded`
  (`src/siena07models.cpp`), with the periods running in parallel threads.
  This replaces the per-period PSOCK split, which needed `nbrNodes` < number
  of observations.
- **More nodes than periods, phases 1–2** (changes results): the
  `nbrNodes` chains are spread over the periods (each gets
  `nbrNodes %/% periods`, the rest go to evenly spaced periods, fixed for the
  run). Per period, the derivatives are averaged over its chains, and in
  phase 2 also the scores. Phase 1 keeps the scores of one chain, because
  they set the standardization of phase 2. If every period has m >= 2
  chains, phase 2 is scaled as for the method of moments (gain × g,
  subphase lengths / g, g = min(√m, 2)). Not with `phase2imp`; phase 3 is
  unchanged. With `nbrNodes` ≤ periods nothing changes.
- **Phase 3:** each period runs `nbrNodes` independent chains, and iteration
  b uses chain b mod `nbrNodes`.
  - All chains start from the phase 2 chain, which is already in
    equilibrium.
  - Lag-1 autocorrelation of the phase 3 scores fell from 0.4 to about 0.05,
    and the standard errors agree with serial ones within their (large)
    Monte Carlo noise.
- **Chains, likelihoods and the chain store:** `mlChainsThreaded` also
  returns the chain and the log likelihood of every iteration, and with
  `addChainToStore` it stores every chain in the order of the iterations.
  So `returnChains`, `lrt` (in phase 3 with the K chains) and `phase2imp`
  run in threads too.
- **Likelihoods of stored chains** (importance sampling, `lrt`,
  `phase2imp`): `getLikelihoods` makes one call for all stored chains
  (`chainLoglikThreaded`), in threads. The results are identical to the
  serial ones (no random numbers are used).
- Serially (no `nbrNodes`) all of this runs through `mlPeriod` and
  `getChainProbabilities` as before, with the C++ speed-ups of sections 2
  and 4.1–4.2.

### 4.4 R side
- **`reformatDerivs`** (`R/maxlikec.r:267`): it now does its sums in base
  matrices with one Matrix conversion at the end. The result is identical,
  including the Matrix class, and it is about 3× faster. This also removes
  the "implicit list embedding of S4 objects" warning with `byWave`.
- **`getScores`** is now parse + compute (`parseMLScoreSpecs` /
  `computeMLScores`), the same code the threads use; about 100 lines less.
- **Dead code removed:** the `byGroup` / `onlyLoglik` branches of
  `maxlikec`, `mlPeriod` and `initializeFRAN`. Only multiSiena's old MCMC
  code used them; Bayes has its own entry points (5.2).

---

## 5. Bayesian estimation (`multi_siena`)

### 5.1 multiSiena integrated
- multiSiena 1.2.40's R code (`multi_siena.r`, `bayesTest.r`,
  `multiprint.r`, `multiGOF.r`, `set_mcmc.r`), its documentation and the
  `smallNetworks` data are part of RSiena. `library(RSiena)` is enough.
- Exported: `multi_siena`, `multi_glue`, `set_algorithm_mcmc`,
  `extract_sienaBayesFit`, `extract_posteriorMeans`, `plotPostMeansMDS`,
  `multi_siena_table` and `shortBayesResults`, plus the S3 methods
  (print/summary/simulate/test_parameter for `sienaBayesFit`).
- multiSiena's own copy of the C++ code and of older RSiena R files is not
  used.
- With the original RSiena C++ code, the integrated version gives results
  identical to multiSiena 1.2.40 for every test case.

### 5.2 Speed (results identical to the integration)
- Two C++ entry points do all groups and periods in one call:
  - `bayesChainSteps`: the MH steps of all chains;
  - `bayesLoglik`: all log likelihoods.
- Before, there was one `.Call` per group and period, and the MH steps also
  computed unused scores and derivatives.
- Log likelihoods are cached: 3 instead of 4 calls per MCMC step.
- With the original sampler, this computes the same Markov chain as
  multiSiena: with rounded proposal covariances the paths agree to 1e-14.
- **`nbrNodes >= 2`** runs the rows (group × period) in threads, with one
  stream per row; reproducible for a seed. In multiSiena it stopped with an
  error (bug 9).
- **`storeScores`** takes the scores from `bayesLoglik` too (in threads with
  `nbrNodes`); they are identical to those of the serial
  `getProbabilitiesFromC`.
- **`prevBayes`** works; it used to stop with an error (bug 10).

### 5.3 Adaptive direction sampling, optional
- `set_algorithm_mcmc(adsChains = K)` with K ≥ 4 runs a population of K
  chains. Each also makes a differential-evolution proposal
  theta + γ(theta_a − theta_b) + e, with a and b from the other half of the
  population (as in Bergm).
- γ is adapted during warming and then fixed; with `adsGammaRandom` it is
  jittered.
- The results of all chains are stacked (print, summary and tests use all of
  them).
- `prevBayes` continues a population, or starts one from a usual run.
- All chains run in one threaded C++ call: each simulation has its own basic
  rate (`EpochSimulation::overrideBasicRate`).
- The default `adsChains = 1` is the usual sampler.

### 5.4 Revised sampler (results change within MCMC error)
- **Scale factors** are tuned by Robbins–Monro during prewarming and
  warming, and fixed in the main phase. The default is now
  `nImproveMH = 0`; `improveMH` had taken 57% of the time with discarded
  draws.
- **Proposal covariances** come from the draws of the first half of warming
  (Haario et al. 2001). They are pooled within ADS chains.
- **Joint shift** of mu and all groupwise theta_j by the same amount (helps
  mu of the rate, the slowest parameter).
- **Cholesky draws** (`cholSafe`, `rmvnormChol`) instead of `mvrnorm`, which
  used an eigendecomposition; last-bit differences no longer flip the sign
  of an eigenvector and change the path.
- **Rates proposed on the log scale** with the Jacobian, instead of
  truncating them at 0.01 (which was not a symmetric MH step).
- **The chains use the current parameters** (bug 12).

### 5.5 Groups with different numbers of periods
- Before, `multi_siena` stopped with "Not all groups have the same number of
  periods".
- **How it works:**
  - The groupwise vector has the rates of the group with the most periods
    (`refGroup`), matched by dependent variable and period (`groupSlots`).
  - For a group with fewer periods, the rates of its missing periods are
    latent: they are drawn by Gibbs from their conditional normal given mu,
    Sigma and the group's other parameters (`sampleLatent`).
  - They have no likelihood, so the posterior of everything else is that of
    the model without those periods.
- With one period per group, the results are identical to before.
- Print, summary, `extract_posteriorMeans`, `test_parameter`, `simulate`,
  ADS, `prevBayes` and `multi_glue` handle it.

### 5.6 Other fixes
- Bugs 18–24 fixed (section 6.4).
- Bugs 11, 13, 14, 25 and 26 noted (section 7.3).
- With `incidentalBasicRates = TRUE`, `priorMu` / `priorSigma` could not be
  given (two checks required different lengths); fixed.

### 5.7 `get_priors(effects)`: the prior arguments, named
- New exported function. It returns a list with `priorMu`, `priorSigma`,
  `priorDf`, `priorKappa`, `priorMeanEta`, `priorSigEta` and
  `priorRatesFromData`, with the dimensions `multi_siena` requires for the
  effects object and with the defaults `multi_siena` uses.
- Every element is named after its effect: variable, short name,
  covariates or variables, `parm` if not 0, type if not eval (e.g.
  `friendship.egoX.sex`, `friendship.recip.endow`,
  `friendship.Rate.period1`; interactions `friendship.egoX.sex:recip`).
  So users change priors by name instead of working out which position
  belongs to which random, fixed or rate parameter.
- Use: `priors <- get_priors(eff)`, change by name, then
  `do.call(multi_siena, c(list(data = ..., effects = eff, ...), priors))`.
  Unchanged, it gives the same chains as no prior arguments.

---

## 6. Bugs that were fixed

### 6.1 Effects (change results only for models that use them)

#### F1. avDeg — average out-degree
- **Description (manual):** the out-degree of i multiplied by the average
  out-degree, centred by the internal parameter p. It is a
  network-by-period level effect.
- **Manual formula:** s_i(x) = Σ_j x_ij ( (1/n) Σ_h x_h+ − p ) =
  x_i+ ( x_++/n − p ).
- **C++ in 1.6.14** (`AverageDegreeEffect.cpp`, `calculateContribution`):
  ```cpp
  change = Σ_j outDegree(j);
  change = (change + outDegree(ego)) / n - lcentering;
  if (outTieExists(alter)) change = change - (2/n);
  else                     change = change + (2/n);
  ```
- **What it should be, and why:**
  - The contribution must be the change of s_i when the tie i→j is toggled.
    With T = x_++ and d = x_i+ in the network without the tie, the change
    is (d+1)((T+1)/n − p) − d(T/n − p) = (T + d + 1)/n − p.
  - In the current network that is (x_++ + x_i+ + 1)/n − p if there is no
    tie, and (x_++ + x_i+ − 1)/n − p if there is one.
  - The old code had two errors:
    - the correction was ±2/n instead of ±1/n;
    - `2/n` is integer division, so it is 0 for n > 2 and no correction was
      applied at all.
  - The simulation therefore used the midpoint (x_++ + x_i+)/n − p. The
    statistic (`egoStatistic`) was correct, so the simulated model and the
    fitted statistic did not match.
- **Now** (`AverageDegreeEffect.cpp:57-75`, and the batched version
  `:95-122`):
  ```cpp
  double sum = total + outDegree(ego);
  sum = outTieExists(alter) ? sum - 1 : sum + 1;
  return sum / n - lcentering;
  ```
- **Effect on s50** (density + recip + avDeg): avDeg −1.61 → −1.94 (se 2.7),
  density −1.75 → −1.61 (se 1.06). The change is small for n = 50 but
  systematic, and larger for small networks.

#### F2. sameXTransTrip, diffXTransTrip, sameXTransRecTrip, diffXTransRecTrip
- **Description:** transitive triplets i→h→j←i in which i and j have the
  same (or different) covariate value.
- **Manual formula:** s_i(x) = Σ_j x_ij x_ih x_hj I{v_i = v_j} (sameX…) or
  I{v_i ≠ v_j} (diffX…).
- **C++ in 1.6.14** (`SameCovariateTransitiveTripletsEffect.cpp`, the same
  in `…ReciprocatedTripletsEffect.cpp`):
  ```cpp
  bool inequalityCondition(int a) const   // called with value(h) - value(ego)
  { if (lsame) return (abs(a) < EPSILON); else return (abs(a) >= EPSILON); }
  ```
- **What it should be, and why:**
  - The covariate difference is a `double`, but the parameter is `int`, so
    it is truncated towards zero first.
  - For a non-integer covariate, any two actors less than 1 apart count as
    "same": 2.3 and 3.1 are "same", while 2.9 and 4.0 are not.
  - Statistic and contribution use the same test, so the model was
    internally consistent, but it did not mean what the manual says.
- **Now:**
  ```cpp
  bool inequalityCondition(double a) const
  { if (lsame) return (fabs(a) < EPSILON); else return (fabs(a) >= EPSILON); }
  ```
- **Effect:** none for integer-valued covariates, which is the intended use;
  checked to be identical. For a non-integer covariate the targets change,
  for example 120 → 4 same-z triplets.

### 6.2 C++ infrastructure (no change of results)
| id | what was wrong | fix |
|---|---|---|
| B1 | C++ exceptions were not caught at the `.Call` boundary; the terminate handler called `Rf_error` (undefined behaviour, could crash R) | `SafeCall` wrapper on all entry points |
| B2 | `new`/`delete` of simulation objects leaked on every error | `std::unique_ptr` |
| — | `mlInitializeSubProcesses` leaked one chain per period per start | `unique_ptr` |
| — | `deleteData` used an iterator after `erase` | range-for, then delete |
| B3 | `EpochSimulation::derivative(e1, e2)` copied a whole map on every call (K² times per ministep) | `const &` |
| — | `derivative(pEffect)` always returned an empty map (a shadowed local) | return the found map |
| B4 | `calculateLikelihood` checked the dummy last ministep for a non-finite value, so the check never fired | checks `loglik` |
| B6 | with `STANDALONE`, `nextExponential` etc. had no return statement | dead code removed |
| B7 | `getChainProbabilities`: dead `if (deriv)` branches with a possibly uninitialised pointer | removed |
| B8 | `mlPeriod` duplicated freshly allocated R objects | removed |
| — | the "total probability non-positive" path leaked an iterator | deleted before the throw |

### 6.3 Algorithm
- **F5. Endless loop with model type B** (`NetworkVariable.cpp:2196-2223`):
  - For undirected networks with BFORCE/BAGREE/BJOINT, the alter is redrawn
    `while (alter == ego)`. If no other actor has a positive rate, this
    never ends.
  - Now the loop also requires the other actors' total rate > 0; otherwise
    it is "no change".
  - Identical results when the guard is not hit.
- **F6. Phase 2 with `nbrNodes` did not converge**
  (`R/siena07.r`, `nodeScaling`):
  - The old rule multiplied the gain by √nbrNodes and divided the subphase
    lengths by nbrNodes. With 16 nodes, `tconv.max` was 0.8–1.8 on all
    seeds.
  - Averaging m simulations reduces the noise of a step, but does not speed
    up its deterministic progress, which goes with gain × number of steps.
  - Now gain × g and lengths ÷ g, with g = min(√m, 2). This changes results
    with `nbrNodes >= 2` within MC error.
- **ML with `lrt = TRUE` always stopped** at the end of phase 3:
  `R/phase3.r:486` called `"clearStoredChains"` by its name, which
  `R_forceSymbols` does not allow. Now `C_clearStoredChains`; a crash only.
- **`effectsDocumentation.r:124`:** `class(x) == "character"` was used to
  test an `all.equal` result; now `!isTRUE(x)`.
- **`thetaBound` table** (`R/phase2.r:543`): when a parameter left
  `thetaBound`, only large positive parameters were marked `*****`
  (`abs(theta > bound)`); now `abs(theta) > bound`. Message only.

### 6.4 multi_siena (in multiSiena 1.2.40)
| # | what was wrong | consequence | status |
|---|---|---|---|
| 9 | `nbrNodes >= 2`: `parRapply` concatenated the per-row lists, then `lapply(anss, "[[", 7)` failed | stop "subscript out of bounds" | superseded: `nbrNodes` now means threads (5.2) |
| 10 | `endPhase1`/`endPhase2` were only computed in the warming branch, which `prevBayes` skips | `prevBayes` always stopped | fixed (crash only) |
| 12 | `zsmall` was made once per cycle, so the SAOM chains ran with the parameters of the start of the cycle, up to `nrunMH − 1` updates old | not the textbook Gibbs scheme | fixed, results change within MCMC error |
| 17 | with `nSampRates >= 1`, the rate-only proposal kept the current non-rate values in the *change* vector, so `theta + change` doubled them | wrong proposals (option, default 0) | fixed by the log-rate rewrite |
| 18 | `sampleMuSigma` read the non-NA `thetaMat` values column by column in blocks of nGroup; the rate columns are group by group, so with P ≥ 2 periods "rate 1" = (g1p1, g1p2, g2p1, g2p2) | **mu and Sigma of the rates mixed groups and periods**, and the group rates were shrunk towards them; one period per group was not affected | fixed (results change for ≥ 2 periods) |
| 19 | `ratePositions` lists the rates period-major, but `thetaMat` is variable-major; averages paired them by position | with ≥ 2 dependent variables and ≥ 2 periods, **print/summary showed rates of the wrong variable/period**, and the start rates were truncated at another rate's bound; the MCMC itself was right | fixed (`bayesRateMap`) |
| 20 | `summary` used `x$priorPrecEta`, which does not exist | `summary` stopped with `priorSigEta` | fixed |
| 21 | `priorPrec[f, f][i, i] <-` on a 1 × 1 submatrix, which drops to a number | stop with exactly one non-varying effect and `priorSigEta` | fixed |
| 22 | `multi_glue` compared `z1$rates`, which does not exist | gluing stopped with `priorRatesFromData = 2` | fixed |
| 23 | `getNames`: `length(x <= 1)` instead of `length(x) <= 1` | the label " (period 1)" was always dropped | fixed (labels only) |
| 24 | the `priorMu` length check used group 2, and the prior positions used group 1 | wrong with one group, or with unequal periods | fixed (reference group) |

---

## 7. Bugs that are suggested but not fixed

These are in 1.6.14 itself, and fixing them would change results, so they
are left for the maintainers. `bugs_repro.R` reproduces each one with
unchanged 1.6.14 (section 8).

Notation for the behaviour effects:
- z_i is the behaviour of i, centred unless stated otherwise;
- d = ±1 is the step;
- r is the range;
- sim_ij = 1 − |z_i − z_j|/r, and sim̄ is its mean over all dyads;
- the **contribution** is what the simulation adds to the objective
  function per unit of theta for a step d. It must equal
  s_i(z_i + d) − s_i(z_i); otherwise the simulated model is not the model
  of the manual. For MoM, the targets use the statistic s_i while the
  simulation uses the contribution, so a mismatch biases the estimates.

### 7.1 Clear bugs (effects 1–5 and 16; also 15 and 5a)

#### 1. totSim (and totSimPopAlt) — total similarity
- **Description:** the sum of centred similarity scores between i and the
  actors i is tied to.
- **Manual formula:** s_i(x, z) = Σ_j x_ij (sim_ij − sim̄).
- **C++** (`SimilarityEffect.cpp:150-162`, `calculateChangeContribution`):
  ```cpp
  contribution = ((double) totalChange) / this->range();
  if (this->laverage)
      contribution /= pNetwork->outDegree(actor);
  else
  {
      if (this->lhi && this->llo && this->lcenter)
          contribution -= (pNetwork->outDegree(actor) * this->similarityMean());
  }
  ```
- **What it should be:**
  ```cpp
  contribution = ((double) totalChange) / this->range();
  if (this->laverage)
      contribution /= pNetwork->outDegree(actor);
  // no centring term: delete lines 158-161
  ```
- **Why:**
  - The centring term −x_i+ · sim̄ in s_i does not depend on z_i, so it
    cancels in s_i(z_i + d) − s_i(z_i).
  - The code subtracts it anyway, so every step (up or down) gets an extra
    −x_i+ · sim̄: a penalty on change that grows with out-degree. Up then
    down does not return to 0; it gives −2 x_i+ sim̄ (12.1 in the check).
  - avSim (the average version) does not have this branch and is correct.
  - The centring in `egoStatistic` (line 232) is correct and stays.
- **Consequence:**
  - The model fitted behaves like totSim plus a hidden "−sim̄ × out-degree ×
    |change|" term.
  - Because outdeg (the behaviour effect) is usually also in the model, part
    of the problem is absorbed, but not all: the term applies to both
    directions, which no linear effect can mimic.
  - totSim estimates, and those correlated with it, would change.

#### 2. avSimPopAlt, totSimPopAlt — similarity × popularity of alter
- **Description:** the similarity of i to each alter, weighted by the
  alter's in-degree.
- **Manual formula:** s_i = Σ_j x_ij x_+j (sim_ij − sim̄) (tot), divided by
  x_i+ (av).
- **C++** (`NetworkDependentBehaviorEffect.cpp:376-389`, `computeOutRow`):
  ```cpp
  if (this->value(j) > vego) { lnumberAlterHigher[i]++; lnumberAlterHigherPop[i] += inDegree(j); }
  else if (this->value(j) < vego) { lnumberAlterLower[i]++; lnumberAlterLowerPop[i] += inDegree(j); }
  else { lnumberAlterEqual[i]++;
         lnumberAlterHigherPop[i] += pNetwork->inDegree(j); }   // line 387
  ```
- **What it should be:**
  ```cpp
  else { lnumberAlterEqual[i]++;
         lnumberAlterEqualPop[i] += pNetwork->inDegree(j); }
  ```
- **Why:**
  - `SimilarityEffect::calculateChangeContribution` (lines 95-120) uses
    HigherPop, EqualPop and LowerPop separately. For an up step it adds
    HigherPop and subtracts EqualPop and LowerPop: moving away from an equal
    alter lowers similarity.
  - Equal alters are added to HigherPop, and EqualPop is never incremented
    (always 0). An equal alter therefore counts as +x_+j instead of −x_+j.
  - The non-popularity counts (`lnumberAlterEqual`) are right; only the
    `Pop` line is a copy-paste slip.

#### 3. avAltPop, totAltPop — alter behaviour × popularity of alter
- **Description:** i's behaviour times the (average or total) behaviour of
  i's alters, weighted by their in-degrees.
- **Manual formula:** s_i = z_i · x_i+^{-1} Σ_j x_ij x_+j z_j (av), without
  x_i+^{-1} (tot).
- **C++** (`AverageAlterEffect.cpp:63-90`):
  ```cpp
  contribution = totalAlterValue(actor);
  if (pNetwork->outDegree(actor) > 0)
  {
      if (this->lalterPopularity)
      {
          for (IncidentTieIterator iter = pNetwork->outTies(actor); iter.valid(); iter.next())
          {
              int j = iter.actor();
              contribution += (this->centeredValue(j)) * (pNetwork->inDegree(j));
          }
      }
      else
      {
          contribution = difference * totalAlterValue(actor);
      }
      if (this->ldivide) contribution /= pNetwork->outDegree(actor);
  }
  ```
- **What it should be:**
  ```cpp
  if (this->lalterPopularity)
  {
      contribution = 0;
      for (...) contribution += centeredValue(j) * inDegree(j);
      contribution *= difference;
  }
  ```
- **Why:**
  - s_i is linear in z_i, so its change is d · Σ_j x_ij x_+j z_j (÷ x_i+).
  - In the popularity branch the code starts from Σ_j x_ij z_j (the
    non-popularity total, which does not belong there) and never multiplies
    by `difference`. So an up step and a down step get the **same** sign.
  - In the check, contribution(down)/contribution(up) ≈ +1.1 instead of −1.

#### 4. avXAltDist2 family (8 effects) — covariate of alters at distance 2
- **Effects:** avXAltDist2, totXAltDist2, avTXAltDist2, totAXAltDist2, and
  the `InAltDist2` versions.
- **Description:** i's behaviour times the average, over i's alters j, of
  the average covariate V of j's own alters, excluding i.
- **Manual formula:** s_i = z_i ( Σ_j x_ij v̆_j^(−i) ) / x_i+, with
  v̆_j^(−i) = Σ_{h≠i} x_jh v_h / (x_j+ − x_ji).
- **C++** (`AltersDist2CovariateAverageEffect.cpp:69-74`; the same in
  `AltersInDist2CovariateAverageEffect.cpp:74`):
  ```cpp
  double alterValue = this->totalAlterValue(iter.actor());   // sum of V over j's alters
  int tieValue = this->pNetwork()->tieValue(iter.actor(), actor);
  if (tieValue == 1)
      alterValue -= this->centeredValue(actor);   // ego's BEHAVIOUR
  ```
- **What it should be:**
  ```cpp
  if (tieValue == 1)
      alterValue -= <ego's centred covariate value>;   // e.g. this->covariateValue(actor)
  ```
  This should be on the same centred scale that `totalAlterValue` sums.
- **Why:**
  - To exclude i from j's total of V, i's **covariate** value must be
    subtracted. The code subtracts i's **behaviour**, z_i.
  - The contribution then depends on z_i, although s_i is linear in z_i
    (its change per step cannot depend on z_i).
  - In the behaviour versions (avAltDist2, `AverageAlterDist2Effect.cpp:78`)
    the variable *is* the behaviour, so subtracting `centeredValue` is right
    there; this looks like a copy from that file.

#### 5. settingSizeActInv — sum of inverse setting sizes
- **Description** (`allEffects.csv`): "Sum of inverse setting sizes+1",
  parm 0. The manual has no formula.
- **C++** (`SettingSizeEffect.cpp`):
  ```cpp
  this->levalLog  = (fabs(this->lparameter) < 1e-4);   // line 36: parm 0 -> log
  ...
  // egoStatistic, lines 109-120
  if (this->levalLog)       statistic = log(size);
  else if (this->levalSqrt) statistic = sqrt(size);
  else if (this->linv)      statistic = 1/(size+1);      // int size
  ```
- **What it should be:**
  ```cpp
  if (this->linv)           statistic = 1.0/(size+1);
  else if (this->levalLog)  statistic = log(size);
  else if (this->levalSqrt) statistic = sqrt(size);
  ```
- **Why:**
  - settingSizeActInv has parm 0 in `allEffects.csv`, so `levalLog` is true
    and its statistic is log(size). The contribution, however, uses the
    `linv` flag and computes 1/(c+1). Statistic and contribution are of
    different functions.
  - If the `linv` branch were reached, `1/(size+1)` with `int size` is 0 for
    every size ≥ 1.
  - In practice it cannot be reached at present, because of bug 15.

#### 15. No settings model can be specified (R crash)
- **Code:** `R/sienaDataCreate.r:1691` (`describeTheSetting`) does
  `rownames(dts) <- 1:seq_len(dtsn)` with `dtsn` a character vector.
- **Consequence:** `getEffects` calls it for every variable with settings and
  stops with "argument must be coercible to non-negative integer".
- **Should be:** `rownames(dts) <- seq_along(dtsn)`.

#### 16. quad_cc — quadratic shape, centred at the current mean
- **Description:** quadratic shape, centred at the contemporaneous mean
  instead of the overall mean.
- **Manual formula:** s_i = (z_i − z̄)², z̄ the current mean.
- **C++** (`QuadraticShapeCcEffect.cpp:36-42`):
  ```cpp
  for (int i = 0; i < n; i++) currentMean += this->value(i);   // raw values
  currentMean /= n;
  return (2 * this->value(actor) - currentMean + difference) * difference;
  ```
- **What it should be:**
  ```cpp
  return (2 * (this->value(actor) - currentMean) + difference) * difference;
  ```
- **Why:**
  - (z_i + d − z̄)² − (z_i − z̄)² = (2(z_i − z̄) + d) · d.
  - The code has 2z_i − z̄ instead of 2z_i − 2z̄, which is off by z̄ · d. For
    s50 drinking that is 2.9 per step, against contributions of order 1.
  - `egoStatistic` is right. A further 1/n effect remains: z̄ itself moves
    with z_i (question 8).

#### 5a. ML with `returnDeps = TRUE`: the rate scores are 0
- **Code:** `src/siena07models.cpp`, `mlPeriod`:
  ```cpp
  if (returnDeps) { pMLSimulation->gotoLastState(); ... }        // line 1419-1422
  ...
  getScores(EFFECTSLIST, period, group, pMLSimulation.get(), &derivs, &score);   // line 1474
  ```
  `mlChainsThreaded` has the same order (lines 1807, 1812).
- **Why it is wrong:** `gotoLastState` resets the variables, and with them
  the accumulated rate scores, before the scores are read.
- **Consequence:** with `maxlike = TRUE`, `returnDeps = TRUE` gives
  different rate estimates and standard errors than `FALSE`. On s50, max
  |Δθ| was 1.41, and the phase 3 rate scores were exactly 0.
- **Should be:** read the scores first, then go to the last state (move the
  `returnDeps` block after `getScores` / `computeMLScores`).

### 7.2 Questions of definition (code and manual differ; possibly by design)

For these, the contribution is not the change of the manual's s_i. The
simulation is a valid model, but not exactly the one the manual describes.
For MoM, any statistic gives consistent estimates, so this matters for
interpretation and for agreement between the statistic and the model.

#### 6a. inPopX — in-degree popularity weighted by sender's V
- **Manual formula:** s_i = Σ_j x_ij Σ_h x_hj v_h.
- **C++** (`CovariateDegreeFunction::value(alter)`, lines 62-116): the
  contribution of toggling i→j is f(j) = Σ_h x_hj v_h in the **current**
  network.
- **What the change is:** adding i→j adds the term for j, which then
  includes h = i: Σ_{h≠i} x_hj v_h + v_i.
  - If the tie exists, f(j) already contains v_i, so the contribution is
    right.
  - If it does not, f(j) is short by v_i.
  - So the contribution is off by v_i on creation steps only.
- **Possible fix:** add v_i when `!outTieExists(alter)`, or document the
  effect as an "alter function" effect.

#### 6b. outActX — out-degree activity weighted by receiver's V
- **Manual formula:** s_i = Σ_j x_ij Σ_h x_ih v_h = x_i+ W_i, with
  W_i = Σ_h x_ih v_h.
- **C++:** the same function with `lforEgo`; the contribution is W_i.
- **What the change is:** adding i→j gives (x_i+ + 1)(W_i + v_j) − x_i+ W_i
  = W_i + (x_i+ + 1) v_j.
- **Possible fix:** contribution W_i + (x_i+ + 1) v_j, or redefine s_i to
  match W_i.

#### 6c. The same pattern
reciPop, reciPopSqrt, simDist2, sameXReciAct, diffXReciAct, homXTransRecTrip,
toAny, homXOutAct2: the contribution is an alter function in the current
state. It differs depending on whether the tie exists and/or on the order of
changes.

#### 7. Effects that count only part of the change
simXTransTrip, crossXOutAct, sameXTransRecTrip, diffXTransRecTrip,
sameXWClosure, diffXWClosure and from.w.ind count only the configurations
that i→j *closes*, not those in which i→j is another leg. That is like the
documented elementary effect transTrip1, but these are documented as
ordinary evaluation effects.

#### 8. Small approximations
- quad_cc, avAlt_cc and totAlt_cc ignore that the current mean changes
  with z_i itself (order 1/n). indegAvGroup and indegTotGroup did so too;
  the merged branch `lessLocal-pr` corrected them (section 9).
- `constant`: the contribution is −1 for every change, while the statistic
  is −|z_i − z_i(start)|.

### 7.3 multi_siena, not fixed
| # | what | consequence | why not fixed |
|---|---|---|---|
| 11 | `storeAll = TRUE`: `zm$accepts` (nGroup × nrunMH) and `z$acceptances` (rows × nGroup) are transposed, and `numberRows` leaves out the warming rows | stops "subscript out of bounds" | the storage layout must be decided first |
| 13 | `initializeBayes` does `nwarm <<- 5`, `nmain <<- 5 + nwarm` | the minimums are written into the user's global environment and never applied in `multi_siena`; a user variable `nmain` can be overwritten | applying them changes results for small nwarm/nmain |
| 14 | `browser()` on error branches (lines 190, 223, 550) | a batch run stops in the debugger | style; maintainers' choice |
| 25 | `savePartial()` after phase 2 writes `PartialBayesResult.RData` even with `saveFreq = 0` | an unrequested file in the working directory | behaviour of the original |
| 26 | the startup estimate is made with `thetaBound = Inf` (lines 2703, 2722), but the next `initializeFRAN` checks the start values against the default 50 | small data can stop with "thetaBound … should be set higher", which the user cannot pass to `multi_siena`; depends on the seed | which bound is intended is the maintainers' choice |
| — | `z$priorMu[z$ratesInVarying] <- 2` runs before `ratesInVarying` exists | does nothing | harmless |
| — | `multi_glue` tests `!is.null(z1$anyPriorEta)` twice (z2 never) | none in practice | harmless |

---

## 8. What `dev/verify/bugs_repro.R` does, and how to read it

**Purpose.** It shows that each bug in section 7 is real, using only the
**unchanged** RSiena 1.6.14 (and multiSiena 1.2.40 for 9–14). Nothing from
this branch is involved, so the maintainers can run it on their own
installation:
```
Rscript dev/verify/bugs_repro.R <library with RSiena 1.6.14> [<library with multiSiena 1.2.40>]
```

**The idea, for the effect bugs (1–8, 15, 16).** For an effect, the model
needs two quantities to agree:
- **(a) the contribution**: what the simulation actually adds to the
  objective function for a change. RSiena has an internal function for it:
  `RSiena:::getChangeContributions(data, effects)`. For a network it gives,
  for each ego i, a vector over alters j (toggle i→j). For a behaviour it
  gives, per ego, three numbers (down, stay, up).
- **(b) the change of the statistic s_i** that the manual defines, when that
  change is made. The script computes it in two ways:
  - **Networks:** it builds data sets whose second observation is the first
    one with and without the tie i→j, and asks the C++ code for the actor
    statistics (`C_getTargets` with `returnActorStatistics = TRUE`).
    (b) is the difference.
  - **Behaviour:** it writes the manual's formula in R (for example
    `rowSums(X1 * (sim(z) - simMean))` for totSim). It first checks that this
    R formula gives the same numbers as the C++ statistic (the line
    "formula = C++ statistic: TRUE"), so that the formula is the one the
    package itself uses. Then it computes (b) as s_i(z_i ± 1) − s_i(z_i).

If (a) ≠ (b), the simulation does not use the change of its own statistic,
and the script prints **BUG REPRODUCED**. Control effects (density,
transTrip, inPop) give (a) = (b) on all toggles, which shows that the method
itself is sound.

**Reading the output, bug by bug:**
- **bug 1** prints, for one ego, the change of s_i up and down, then the
  contribution up and down, and x_i+ · simMean. The contribution equals the
  change minus x_i+ · simMean, which is exactly the extra term.
- **bug 2** prints the largest |contribution − change| over egos that have
  an alter with the same behaviour. Only those egos are affected, because
  only equal alters are miscounted.
- **bug 3** prints contribution(down)/contribution(up) for the first egos.
  For a statistic linear in z_i this must be −1; the output is about +1.1.
- **bug 4** prints contribution(up) minus the manual formula's per-unit
  change. It should be 0.
- **bug 15** calls `getEffects` on data with settings and prints the error.
  The script then works around it in order to reach bug 5.
- **bug 5** prints the C++ statistic of settingSizeActInv for setting sizes
  8, 13 and 2: 2.079, 2.565 and 0.693, which are log(8), log(13) and log(2),
  not 1/9, 1/14 and 1/3.
- **bugs 6 and 7** toggle 40 (for simXTransTrip 150) random ties i→j. For
  each, they compare the contribution with the change of the C++ statistic.
  - They print how many toggles differ, split into absent and present ties.
    For inPopX, only absent ties differ, by v_i.
  - The controls density, transTrip and inPop print "0 of 40 toggles
    differ".
  - The script covers inPopX, outActX and reciPop for question 6, and
    simXTransTrip for question 7. The other effects listed under 6 and 7
    were found with the full checker, `dev/verify/effects_check.R`.
- **bug 16** prints the quad_cc contribution against
  (2(z_i − z̄) + d)d. The difference is d · z̄.
- **bug 5a** runs a small ML estimation twice, with `returnDeps` FALSE and
  TRUE, and prints the phase 3 rate scores: sd ≈ 2.6 against exactly 0.
- **bugs 9–14** run small multiSiena 1.2.40 estimations:
  - **9, 10, 11** use `nbrNodes = 2`, `prevBayes` and `storeAll = TRUE`
    respectively, and print the error each one stops with.
  - **12** traces the chain step function and counts how many of its calls
    got a `thetaMat` other than the current one.
  - **13** asks for `nwarm = 2` and shows that `nwarm` then appears in the
    global environment, while the result keeps 2.
  - **14** shows `acceptsEta` in the global environment, and counts the
    `browser()` calls.

In short, every "BUG REPRODUCED" line means: in the original package, the
number the simulation uses for a change is not the change of the statistic
that the manual (and the package's own statistic) defines.

---

## 9. Upstream branches merged

`robert` now contains every branch of `stocnet/rsiena` with new features,
except `sienaMargins`, so merging `robert` needs no further merges of
these branches. Details and conflict resolutions: `dev/CHANGES_robert.md`
section 13. Backup of `robert` before the merges: local branch
`robert-before-upstream-merges`.

| branch | status |
|---|---|
| `develop` (RSiena 1.6.15: pkgdown site, NEWS format) | merged; s50 results identical |
| released RSiena 1.6.15 (tag `v1.6.15`: `combi_sienaFit`, `write_result(fileName = "")`) | merged; conflicts in CHANGES 13.1a |
| `lessLocal-pr` (new effects: `actAlt`, `_nc` variants, GW distance-2 and GWDSP covariate effects, GW exposure rate effects, corrected group-level effects; build from `src/sources.list`) | merged, keeping our speed-ups in the covariate classes; all identity checks equal to the pre-merge build; one crash in their `totDist2_nc` fixed |
| `lessLocal` | contained in `lessLocal-pr` |
| `sienaMargins` (marginal effects, predict, entropy, sienaRI rewrite) | not merged: left to Christian Steglich and Daniel Gotthardt to finish first (based on 1.6.11, conflicts with the 1.6.15 `interpret_size`); points for its merge in CHANGES 13.3 |
| `origin/patch-1`, `origin/tidymodels` | not merged: superseded reformatting; unfinished 2021 stub |

The manual PDF (`docs/manual/RSiena_Manual.pdf`) still has to be rebuilt
from the merged `.tex` (the new effects).