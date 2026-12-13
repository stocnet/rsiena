# Changes on branch `robert` against RSiena 1.6.14

Base: commit `2c36ea4` (RSiena 1.6.14, "Merge pull request #155"); for the
Bayesian code, multiSiena 1.2.40.

This document lists what is different from the base, grouped by where the
change is and what it does. For each change it gives the place (file,
function, line), the reason, the effect on results and how it was checked.
Line numbers are those of the current files. `dev/STATE_robert.md` is the
short overview of the same changes.

Version: 1.7.0. Sections 1 to 13 were first submitted as version 1.7,
sections 14 to 25 as 1.7.1; neither was released, and both are now 1.7.0,
which also contains the released RSiena 1.6.15 (section 13.1a). Branch
`1.7.2` is 1.7.0 plus the corrections of effects that change results.

Contents
1. Effect on results
2. Errors, memory and thread safety (C++)
3. Simulation speed (C++)
4. Two effect bugs fixed (results change for these effects)
5. Parallel execution with `nbrNodes`
6. Estimation code in R (not parallel)
7. Bayesian estimation (`multi_siena`)
8. Build, documentation and tests
9. Verification
10. Benchmarks
11. Development tools in `dev/verify`
12. Potential bugs (found, not changed)
13. Upstream branches merged into `robert`

---

## 1. Effect on results

| what | results |
|---|---|
| Default call (no `nbrNodes`): all code changes of sections 2, 3, 6 | bit-identical to 1.6.14 (same random numbers, same theta, se, `sf`), except below |
| `fastExp` and the reciprocal normalisation (3.2) | the continuous behaviour model (ex4) differs in the last bits (≤ 7e-12); all other test models identical |
| avDeg; sameXTransTrip, diffXTransTrip, sameXTransRecTrip, diffXTransRecTrip with non-integer covariates (section 4) | **changed on purpose** (bug fixes); models without these effects are not affected |
| `nbrNodes >= 2` (section 5) | other random numbers (one stream per simulated period), so results agree with serial runs within Monte Carlo error; reproducible for a given seed and `nbrNodes` |
| Phase 2 with several simulations per step (5.4), ML with more nodes than periods (5.5) | other algorithm constants; within Monte Carlo error |
| `multi_siena` sampler (7.3, 7.5) | within MCMC error of multiSiena 1.2.40; groups with 2 or more periods change through the fix of potential bug 18 |
| Crash fixes (`lrt`, `prevBayes`, `summary` with `priorSigEta`, ...) | no result changes where the code worked |
| `returnDeps = k` (6.1) | new argument value; `TRUE` / `FALSE` unchanged |
| Merged upstream branches (13): `develop`, `lessLocal-pr` | identical for all test models; the group-level effects corrected in `lessLocal-pr` (indegAvGroup, indegTotGroup and others) change for models that use them |

---

## 2. Errors, memory and thread safety (C++)

None of these changes results.

### 2.1 Exception-safe entry points (`src/init.cpp:28-65`)
- **Before:** about 240 `throw` statements in the C++ code were not caught
  at any `.Call` entry point. The package relied on
  `std::set_terminate(Rterminate)`, whose handler called `Rf_error`:
  undefined behaviour, installed only after `setupData`, and blind to
  exceptions not derived from `std::exception`.
- **Now:** `CALLDEF` (line 65) registers every routine through the template
  `SafeCall<&f>::call` (28). It catches every exception, copies the message
  into a buffer, lets all C++ objects be destroyed, and then calls
  `Rf_error("<message> (exception in RSiena C++ code)")`. `Rterminate`
  (`siena07utilities.cpp/.h`) and its installation in `siena07setup.cpp`
  are removed. The R names (`C_forwardModel`, ...) are unchanged.
- **Check:** forcing "more than 1000000 steps" (rate 1e6) gives a normal R
  error and the session continues.

### 2.2 `throw` instead of `Rf_error` inside the simulation
- `EpochSimulation::runEpoch` (`src/model/EpochSimulation.cpp:343`),
  `updateContinuousVariablesAndScores`, and the error sites in
  `NetworkVariable.cpp` (10), `BehaviorVariable.cpp` (3), `Model.cpp` (2),
  `SdeSimulation.cpp` (1), `PrimaryLayer.cpp` (3), `ml/Chain.cpp` (2),
  `calculatePermissibleChanges` (`NetworkVariable.cpp:829`) and
  `calculateTieFlipContributions` (929).
- **Why:** `Rf_error` jumps over the C++ frames, so destructors never ran
  and memory leaked; on a worker thread it must never be called. A `throw`
  reaches R through `SafeCall` with the same message.

### 2.3 Memory and iterator errors
| place | what was wrong | fix |
|---|---|---|
| `forwardModel`, `mlPeriod`, `getChainProbabilities` (`src/siena07models.cpp:542, 1305, 2319`), `mlMakeChains` (`siena07setup.cpp`) | `new`/`delete` of the simulation leaked on every error | `std::unique_ptr`; in `getChainProbabilities` the index check comes before the allocation |
| `mlInitializeSubProcesses` (`siena07setup.cpp`) | the chain from `makeChainFromList` was never freed (`Model::chainStore` stores a copy): one leak per period per start | `std::unique_ptr` |
| `deleteData` (`siena07setup.cpp`) | iterator used after `erase` | range-for, then delete the vector |
| `NetworkVariable::calculateTieFlipProbabilities` (1192), "total probability non-positive" | the iterator leaked before the throw | deleted before the throw |
| `Model::clearChainStore` (`src/model/Model.cpp:781`) | `erase` with a negative count when fewer chains were stored than to keep (undefined; not reached by the old callers) | returns when nothing is to be cleared |

### 2.4 Small errors
| place | what was wrong | fix |
|---|---|---|
| `EpochSimulation::derivative(pEffect)` (956) | a shadowed local: always returned an empty map; its only caller stored it in an unused variable | returns the found map; the unused copy in `getScores` removed |
| `EpochSimulation::calculateLikelihood` (865) | the finiteness check looked at the dummy last ministep, so it never fired | checks `loglik`; `counts` a `std::vector` |
| `src/utils/Random.cpp`, `EpochSimulation.cpp` | dead `STANDALONE` code; with it defined, `nextExponential` etc. had no return statement | removed |
| `getChainProbabilities` (2319) | `deriv` hard-coded to 0, dead `if (deriv)` branches with a possibly uninitialised pointer | removed; result unchanged |
| `mlPeriod` (1305) | `Rf_duplicate` of freshly allocated chain objects (twice the memory) | removed |

### 2.5 No R API calls from worker threads (`src/utils/Utils.cpp:69-74`)
- `setRThread()` records R's thread when the package is loaded
  (`src/init.cpp:103`); `onRThread()` tests it.
- `NetworkVariable.cpp:1664, 1734, 1741` and the "total probability
  non-positive" path printed details with `Rprintf` and then threw; the
  details are now in the exception message (`nanScoreMessage`, line 59).
- The NaN diagnostics in `BehaviorVariable.cpp` and the "loglik not finite"
  message in `EpochSimulation.cpp` only print, and now only on R's thread,
  so serial runs print as before.
- The ML code (`src/model/ml`) has no `unif_rand`, `Rprintf` or `Rf_error`;
  all random draws go through `Random.cpp` (5.2).

---

## 3. Simulation speed (C++)

All changes keep every floating-point operation in the same order, so they
are bit-identical, except `fastExp` and the reciprocal normalisation (3.2).
They are used by the method of moments, ML and Bayes alike.

### 3.1 Tie-flip contributions: batched, effect-major
- **Interface** (`src/model/effects/NetworkEffect.h:96`,
  `NetworkEffect.cpp:123`): `calculateContributions(alters, count, out)`
  computes the contributions of one effect for a list of alters. The default
  calls `calculateContribution` per alter, so every effect works unchanged.
  The macros `SIENA_DECLARE_NETWORK_BATCH_CONTRIBUTIONS` /
  `SIENA_NETWORK_BATCH_CONTRIBUTIONS(Cls)` (`NetworkEffect.h:20-34`) loop over
  the qualified `Cls::calculateContribution`, a direct call the compiler can
  inline; used only for classes without subclasses. `inTieExists` /
  `outTieExists` are inline in the header.
- **`ConfigurationTable::values()`** (and the egocentric table): the whole
  table after the usual "recalculate if stale" check, so a batch makes one
  virtual call instead of one `get` per alter.
- **`NetworkVariable::calculateTieFlipContributions`** (929): one pass over
  the alters (same order) writes the NaN / 0 entries and collects the
  evaluation, endowment and creation alters; then one batched call per
  effect. Signs as before. Scratch lists and buffers are members, sized
  once (`NetworkVariable.h`).
- **Logits in the same pass:** the evaluation loop accumulates
  `evalLogits[k] += parameter * (signs[k] * buffer[k])` over the contiguous
  alters and copies them to `logits[alter]` once; endowment / creation are
  added after, as before. `calculateTieFlipProbabilities` (1192) reads the
  logits and adds only the settings offset. The old path is kept when change
  contributions are returned (it fills that map).
- **Rows stored only when read:** the per-alter contribution rows are
  written only with scores, derivatives or change contributions
  (`storeContributions`); phase 2 and the ML proposals skip them.
- **Overrides** (one table fetch or one ego computation per batch):
  - generic macro: `DensityEffect.cpp:72`, `ReciprocityEffect.cpp:65`,
    `IndegreePopularityEffect.cpp:108`, `CovariateAlterEffect.cpp:101`,
    `CovariateEgoEffect.cpp:126`, `CovariateSimilarityEffect.cpp:84`;
  - hand-written: `TransitiveTripletsEffect.cpp:68`,
    `ThreeCyclesEffect.cpp:57`, `TransitiveTriadsEffect.cpp:55`,
    `TransitiveReciprocatedTripletsEffect.cpp:75`,
    `OutdegreeActivityEffect.cpp:117`.
- **Why identical:** each contribution is a pure function of the current
  state; only the order of independent calls changes.
- **Check:** the effect checker (11.1) compares the batched with the
  single-alter contributions of all 1306 effects that run: 0 mismatches.

### 3.2 Tie-flip probabilities
- **Loop invariants hoisted** in `calculateTieFlipProbabilities` (1192) and
  `calculatePermissibleChanges` (829): effect vectors, flags, step type,
  `oneModeNetwork()`, `upOnly` / `downOnly`, out-degree bound.
- **`fastExp`** (`src/utils/FastMath.h:30`, new): Cephes-style exp (exact
  range reduction, rational approximation, scaling through the exponent
  bits); 4.4 ns against 26.6 ns for the Windows UCRT `std::exp`, maximum
  relative error 3e-16 on [-700, 0]; arguments outside (-708, 709), NaN and
  ±Inf go to `std::exp`. Used for the tie-flip probabilities and
  `BehaviorVariable::calculateProbabilities`. **Not bit-identical** (last
  bits).
- **Normalisation by the reciprocal** of the total (`p *= 1/total`): last
  bit.
- **ML: only the alter needed** (`calculateTieFlipProbabilities(onlyAlter)`,
  called from `NetworkVariable::probability`, 2470): the MH steps need the
  probability of the ministep's own alter and no scores, so only that entry
  is normalised, with the same total. Not for settings models or when
  scores or derivatives are needed. Bit-identical; about 1.5% of ML time.

### 3.3 Networks and caches
- **Range checks** (`src/network/Network.h:97-122`): inline integer tests;
  the message is built only on failure (`throwSenderRange` /
  `throwReceiverRange`, `[[noreturn]]`). Before, every `tieValue`,
  `inDegree`, ... built a `std::string`.
- **`Network::operator=`** (`Network.cpp:85`): with equal dimensions the
  tie maps are assigned in place (node reuse); `OneModeNetwork` keeps its
  reciprocal-degree array. ML resets the network in every MH step.
- **Last change recorded** (`Network.h:97, 160`; set at `Network.cpp:275`,
  reset at 137 and 349): used by the tie-sum caches (3.4).
- **`Cache`** (`src/model/tables/Cache.cpp:69, 100`): a map reference
  instead of a copy per lookup. `NetworkCache::initialize` clears with
  `std::fill`; `Network::n()`, `m()`, `tieCount()` inline.

### 3.4 Effects
- **Covariate access** (`CovariateDependentNetworkEffect.h:113-175`,
  `cacheCovariate` at `.cpp:143`; the same for
  `generic/CovariateNetworkAlterFunction`): once per period, a pointer to a
  constant covariate's values and missing flags, a copy of a changing
  covariate's values for the period (only if that observation exists), the
  overall mean of a behaviour or continuous variable, range and similarity
  mean. `value`, `missing`, `actor_similarity` are inline and evaluate the
  same expressions. Used by egoX, altX, simX, diffX, sameX, higher,
  egoXaltX, simRecipX, ..., and the inPopX and distance-2 covariate
  functions.
- **inPopX, outPopX, inActX, outActX** (`generic/CovariateDegreeFunction.cpp`:
  `tieSum` 122, `updateTieSums` 152, `values` 188; `AlterFunction::values`,
  `AlterFunction.cpp:69`; `GenericNetworkEffect::calculateContributions`,
  `generic/GenericNetworkEffect.cpp:146`): the ego versions compute the
  ego's sum once per batch; the alter versions keep a sum per actor and
  recompute only the actor whose ties changed (same ties, same order), or
  all after a reset. With a behaviour as covariate the per-alter path is
  kept.
- **Distance-2 covariate functions** (`CovariateDistance2NetworkFunction.cpp`:
  `preprocessEgo` 162, `computeOutActor` 215, `computeInActor` 257; altDist2,
  totDist2, altInDist2, totInDist2, simDist2, simEgoDist2, simEgoInDist2 and
  the W variants): the per-actor arrays are kept for the network state and
  updated for the changed actor only.
- **Ego part computed once per batch:** `AlterCovariateActivityEffect.cpp:89`
  (altXOutAct), `SameCovariateActivityEffect.cpp:188` (sameXOutAct,
  diffXOutAct, sameXReciAct, diffXReciAct), `CrossCovariateActivityEffect.cpp:210`
  (crossXOutAct), `TruncatedOutXEffect.cpp:117` (outXMore),
  `HomCovariateActivityEffect.cpp:135` (homXOutAct; one count per distinct
  alter value, per-alter code above 32 values), `AverageDegreeEffect.cpp:95`
  (avDeg: the total out-degree); generic `values()`: `DegreeFunction.cpp:51`,
  `DegreeDistance2Function.cpp:138`, `OutActDistance2Function.cpp:139`,
  `DoubleOutActFunction.cpp:123`.
- **Triad effects with per-ministep tables:** one pass over the ego's
  out-ties fills a per-actor work array instead of a `tieValue` lookup per
  (h, alter): `CovariateTransitiveTripletsEffect.cpp:89` (transTripX),
  `SimilarityTransitiveTripletsEffect.cpp:94` (simXTransTrip),
  `SameCovariateTransitiveTripletsEffect.cpp:117`,
  `SameCovariateTransitiveReciprocatedTripletsEffect.cpp:113`,
  `HomCovariateTransitiveTripletsEffect.cpp:150`,
  `JumpCovariateTransitiveTripletsEffect.cpp:135`; generic
  `SameCovariateInStarFunction.cpp:96`, `SameCovariateOutStarFunction.cpp:97`,
  `SameCovariateTwoPathFunction.cpp:114`, `DifferentCovariateInStarFunction.cpp:102`
  and `DifferentCovariateOutStarFunction.cpp:102` (only with
  `lnotBothDifferent`), `SameCovariateMixedTwoPathFunction.cpp:115`,
  `WeightedMixedTwoPathFunction.cpp:91`. The double loop is one template,
  `addTwoStepPaths` (`src/network/TwoStepPaths.h`), which adds the terms in
  the old order. Sums of doubles start from each alter's own initial term.
  Not changed: `MixedOnlyTwoPathEffect` (toAny).
- **Composite effects pass the batch on:** `ConditionalFunction::values`
  (`ConditionalFunction.cpp:123`) and
  `NetworkInteractionEffect::calculateContributions`
  (`NetworkInteractionEffect.cpp:111`; components multiplied in the old
  order).
- **Check:** `effects_identity.R` (9) simulates every changed effect with a
  nonzero parameter: `sf` and `ssc` identical; the effect checker (11.1).

### 3.5 Behaviour effects (`NetworkDependentBehaviorEffect.cpp`)
- `preprocessEgo` (305) recomputed the alter statistics (`totalAlterValue`,
  the six `numberAlter*` counts, ...) for all n actors on every call. Now it
  compares the state with a snapshot (network pointer, modification count,
  behaviour values), and each row is computed on first use in that state
  (`resetMemo` 211, `computeOutRow` 353, `computeInRow` 400, the old loop
  bodies). avAlt, avSim, totAlt, totSim, ...: a behaviour ministep
  probability 35 µs → 0.66 µs; behaviour statistics 9.75 ms → 0.13 ms.

### 3.6 Statistics, scores and derivatives
- **`NetworkVariable::accumulateScores`** (1605): one pass over the alters,
  each row read sequentially into per-effect accumulators (same order of
  subtraction per effect); NaN checks once at the end.
- **`NetworkEffect::evaluationStatistics`** (`NetworkEffect.cpp:219`):
  ego-outer, effect-inner, so one `Cache::initialize` per ego instead of one
  per (ego, effect); used when no static change contributions are counted.
- **`StatisticCalculator`** (`calculateStatisticsInitNetwork`, 318): the
  current network is used instead of a clone when there are no missing or
  structural ties; `calculateNetworkRateStatistics` (1180) counts the basic
  rate distance with `symmetricDifferenceCount` (`NetworkUtils.cpp:48`)
  instead of building the difference network, when nothing else needs it.
- **Derivatives:** `EpochSimulation::derivative(e1, e2)` (841) takes the
  inner map by reference (it copied it, K² times per ministep);
  `addDerivative` (983) does one lookup (`+=`, same floating-point result).
- **Parse once, compute without R objects** (`src/siena07internals.cpp`):
  `parseStatisticSpecs` (1744) / `computeStatistics` (1898),
  `parseMLScoreSpecs` (2134) / `computeMLScores` (2200),
  `parseActorStatisticEffects` (1686). `getStatistics` (2105), `getScores`
  (2121) and `getActorStatistics` (1668) are wrappers. The R effects list is
  read once on R's thread; this is what makes the threads possible. The one
  difference: an unsupported ML rate effect throws `std::domain_error`
  instead of calling `Rf_error`.

### 3.7 ML chains: incremental `setStateBefore` (`src/model/ml/MLSimulation.cpp:429`)
- Each MH proposal needs the state just before a ministep. It was rebuilt
  from the start of the period. Now the simulation remembers its state as
  "after ministep B plus a log of changes" and moves forward or backward to
  the new position.
- Undo log: `MLUndoRecord` (`src/model/variables/DependentVariable.h:64`),
  recorded by `NetworkChange::makeChange` / `BehaviorChange::makeChange`,
  undone by `MiniStep::undoChange`. Chain change tracking:
  `Chain::markStateBase` (`src/model/ml/Chain.cpp:831`), `lminChangedKey`,
  a serial number per chain. Behaviour variables count their writes.
- The incremental path is taken only if all variables are networks or
  behaviour, the remembered state is valid, it is the same chain, no
  ministep at or before the base changed, and every variable's change count
  matches the log (`MLSimulation.cpp:446-506`); otherwise the full replay.
- Identical (same integer states, random stream untouched). Used for 82% of
  the calls, 9.5 µs instead of 14.6 µs; about 3-4% of ML time.

### 3.8 Model type B: endless loop guarded (`NetworkVariable::calculateModelTypeBProbabilities`, 2305)
- For undirected networks with BFORCE / BAGREE / BJOINT the alter is
  redrawn `while (alter == ego)`. If no other actor has a positive rate,
  this never ends. The loop now also requires the other actors' total rate
  > 0, otherwise "no change". Same draws when the guard is not hit;
  `cumulativeRates` a `std::vector`.
- Test model `x10_symmetric_B` (undirected s50, BFORCE, transTriads):
  identical.

---

## 4. Two effect bugs fixed (results change for these effects)

Models without these effects are not affected (all `run_examples.R` runs
and 4 of 5 `effects_identity.R` groups identical).

### 4.1 avDeg (`src/model/effects/AverageDegreeEffect.cpp:57-75`, batched 95-122)
- **Statistic:** s_i = x_i+ (x_++/n − c). The change for toggling i→j, in
  the current network, is (x_++ + x_i+ + 1)/n − c without the tie and
  (x_++ + x_i+ − 1)/n − c with it.
- **Before:** (x_++ + x_i+)/n − c ± `2/n()`: the intended correction was
  ±2/n instead of ±1/n, and `2/n()` is integer division, 0 for n > 2. So the
  simulation used the midpoint, off by 1/n per change, while the statistic
  (`egoStatistic`) was right.
- **Now:** `(total + outDegree(ego) ± 1)/n - lcentering`, formed in a
  double.
- **Effect** (s50, density + recip + avDeg, n3 = 200, seed 11): targets
  unchanged; avDeg −1.613 → −1.935 (se 2.73), density −1.749 → −1.611
  (se 1.06), recip unchanged. Systematic; larger for small networks.

### 4.2 sameXTransTrip, diffXTransTrip, sameXTransRecTrip, diffXTransRecTrip (`SameCovariateTransitiveTripletsEffect.h:35`, `SameCovariateTransitiveReciprocatedTripletsEffect.h:37`, and the `.cpp`)
- **Before:** `inequalityCondition(int a)` received `value(h) − value(ego)`,
  a double, truncated towards zero; so for a non-integer covariate any
  |difference| < 1 counted as "same" (2.3 and 3.1 same, 2.9 and 4.0 not).
- **Now:** a `double` argument and `fabs`.
- **Effect:** none for integer covariates (identical, checked). For a
  non-integer covariate (s50, alcohol + U(−0.45, 0.45)): targets same-z
  triplets 120 → 4, diff-z 105 → 221, and the estimates change
  accordingly.

---

## 5. Parallel execution with `nbrNodes`

### 5.1 When threads are used (`R/robmon.r:69-111`, `sienaNodesAsThreads` 484, `sienaMLNodesAsThreads` 475)
- With `nbrNodes >= 2` (and `useCluster = TRUE` for `siena07`; `siena()` sets
  it) and no cluster given in `cl`, the work runs in `nbrNodes` threads
  inside the R process. No PSOCK processes are started.
- Without `nbrNodes` everything is serial with R's random numbers, as in
  1.6.14. There are no options, no new arguments and no messages about
  threads.
- A cluster given in `cl` is used as before (PSOCK). PSOCK is also used for
  the parallel-testing seed (`randomseed2`) and for a FRAN other than
  `simstats0c` / `maxlikec`.
- Every other option runs in the threads: finite differences, chains,
  change contributions, actor statistics, log likelihoods, the chain store,
  `lrt`, `phase2imp`, importance sampling, `returnDeps`, and `storeScores`
  in `multi_siena`.

### 5.2 Infrastructure
- **Random streams** (`src/utils/Random.cpp:30-81`): `ThreadRandomStream`,
  xoshiro256++ seeded through splitmix64, installed in a `thread_local`
  pointer. `nextDouble`, `nextInt`, `nextExponential`, `nextGamma`,
  `nextNormal` draw from it when one is installed, and from R otherwise
  (serial results unchanged). Every task (simulated period, chain) gets a
  64-bit seed from R's generator on R's thread before the threads start
  (`drawTaskSeed`, `src/siena07models.cpp:276`), in task order. So a result
  depends on the seed and `nbrNodes`, never on the scheduling.
- **Shared state:** `LogTable` / `SqrtTable` are function-local statics
  filled in the constructor (they were filled lazily); the Model's score and
  derivative flags are per simulation (`EpochSimulation::needScores`,
  `needDerivatives`, `overrideModelFlags`, `EpochSimulation.cpp:1041-1059`);
  a simulation can have its own basic rates (`basicRateParameter` /
  `overrideBasicRate`, 1008-1022, read by `DependentVariable::initialize`,
  `DependentVariable.cpp:626`). Effects, caches and variables belong to
  their simulation; `Data`, `EffectInfo` and `Model` are only read.
- **One thread pool** (`class WorkerPool`, `src/siena07models.cpp:286`;
  `runTasks` 330): an atomic task counter, a stop after the first failure,
  the first exception rethrown on R's thread after the join. Shared
  per-period helpers for the serial and threaded entry points:
  `simulatePeriod` (174), `setUpMLSimulation` (187), `runMLSteps` (202),
  `finishMLChain` (216), `copyMLCounts` (224), `parameterCount` (242),
  `allocateSims` (254).
- **Results back to R:** threads write into preallocated C++ arrays. Chains
  are handed over with their ministep probabilities and change
  contributions (`EpochSimulation::releaseChain`, `EpochSimulation.cpp:722`);
  simulated variables as plain vectors (`SimulatedValues`,
  `copySimulatedValues`, 82-139). All R objects (chains, change
  contributions, actor statistics, `sims`) are made on R's thread after the
  join, and chains are stored on the model in the serial order.

### 5.3 Method of moments
- **`forwardModelThreaded`** (`src/siena07models.cpp:974`, 16 arguments):
  NSIMS simulations, one task per (simulation, group, period). Besides
  statistics and scores it returns, as `forwardModel` does: the seeds of
  every task (`RETURNSEEDS`; given back in `SEEDS`, the simulations repeat
  with the same random numbers), simulated variables, chains (+ data
  frame), log likelihoods, actor statistics, change contributions, and it
  can add the chains to the store. Returns per simulation
  `list(fra, scores, ntim, sims, seeds, chains, logliks,
  changeContributions, actorStats)`.
- **R** (`R/simstatsc.r`): `simstatsThreadable` (193) excludes only the
  parallel-testing seed and a cluster; `simstats0cThreaded` (203) passes all
  options of `simstats0c` and returns its list (seeds as element 7, class
  `"sienaThreadSeeds"`, when finite differences need them); `simstatsNodes`
  (243) gives the `nbrNodes` simulations of an iteration from the threads or
  the cluster; `nameSimulatedDeps` (172) names `sims` for both paths.
- **Phases 1 and 3** (`doPhase1or3Iterations`, `R/phase3.r:660`): one
  threaded call makes the simulations of several iterations; one result is
  taken per iteration, so stores, displays and order are as before. Phase 3
  is rounded up to a multiple of `nbrNodes` (as with PSOCK). With several
  simulations per iteration the chains and change contributions of all of
  them are kept (this was commented out), so `sienaRIDynamics` works.
- **Phase 2** (`R/phase2.r:322`): the `nbrNodes` simulations of a step run
  in threads and are averaged, as the PSOCK path did.
- **Finite differences** (`FiniteDifferences`, `R/phase1.r:493`, 527): the
  base simulations return their seeds; for each parameter the same
  simulations are repeated in one threaded call with those seeds. Before,
  the PSOCK cluster.

### 5.4 Phase 2 with several simulations per step (`nodeScaling`, `R/siena07.r:973`; changes results)
- **Before:** gain × √m and minimum subphase lengths ÷ m (m = `nbrNodes`).
  With 16 nodes (gain 0.8, about 12 steps in subphase 1) it did not
  converge: `tconv.max` 0.8-1.8 on all seeds, PSOCK and threads alike.
  Averaging m simulations reduces the noise of a step, but the progress of
  the iteration goes with gain × number of steps.
- **Now:** g = min(√m, 2); gain × g; minimum subphase lengths and the 200
  extra iterations (`n2maximum`) ÷ g (`z$nodeScale`, set at `siena07.r:155,
  393`, used in `AnnouncePhase` 631, 641). Gain × steps is as with one
  simulation, the noise per step no larger (g²/m ≤ 1), and the gain at most
  0.4. Also for PSOCK clusters.
- **Rules tried** (s50, 4 seeds, m = 2-24; m = 16 shown):

| rule (gain ×, lengths ÷) | tconv.max | note |
|---|---|---|
| √m, m (old) | 0.84-1.85 | not converged |
| √m, √m | 0.91-1.46 | gain too large |
| m^¼, √m | 0.09-0.25 | converges |
| 1, √m | 0.10-0.16 | too few steps for a large model |
| 1, 1 | 0.11-0.16 | most simulations |
| **min(√m, 2), same** | 0.10-0.15 | chosen |

- With 4 nodes this runs about twice the phase 2 simulations of the old
  rule.

### 5.5 Maximum likelihood (`mlChainsThreaded`, `src/siena07models.cpp:1573`)
- **Every ML iteration** of phases 1-3 (`maxlikec`, `R/maxlikec.r:13`;
  `mlThreadable` 134; `maxlikecThreaded` 186) runs the periods (rows of
  `callGrid`) in threads. This replaces the per-period PSOCK split, which
  needed `nbrNodes` < number of observations. Per iteration it does what
  `mlPeriod` does (`setUpMLSimulation`, `runMLSteps`, `finishMLChain`).
- **Phase 3: `nbrNodes` independent chains per period**; iteration b uses
  chain b mod `nbrNodes`; all start from the phase 2 chain, which is in
  equilibrium. Lag-1 autocorrelation of the phase 3 scores 0.4 → about
  0.05; the standard errors agree with serial ones within their noise (the
  rate information is a small difference of two large numbers). The
  adapted permutation length is the mean over the chains.
- **More nodes than periods, phases 1-2** (`mlChainsPerRow`, `maxlikec.r:144`;
  `CHAINSPERROW`, `AVERAGESCORES` of `mlChainsThreaded`, 1553-1563,
  1610-1632, 1665-1681, 1827-1875; set in `R/robmon.r:95-110`):
  - Why: with one chain per period, the extra nodes were idle in phases 1-2.
  - Every period gets `nbrNodes %/% periods` chains; the remaining
    `nbrNodes %% periods` go to evenly spaced periods (rows
    `round(seq(1, periods, length.out = rest))`), fixed for the run, so
    every chain stays in equilibrium for its period. Example: 10 periods,
    12 nodes: periods 1 and 10 get 2 chains.
  - Per iteration and period the derivatives (`dff`) are averaged over the
    period's chains, and in phase 2 also the scores. Phase 1 keeps the
    scores of the first chain, because they give the standardization and
    `sf.invcov` of phase 2, which must have the variance of one chain.
    Phase 3 is not averaged: its score covariance enters the information
    (mean dff − cov sf), and averaging would shrink it.
  - The counts, simulated values, log likelihood and returned chain are
    those of the first chain. The extra chains start as copies of the
    period's stored chain and are stored with it; at the start of phase 3
    the store is cut to one chain per period (`mlTrimChains`,
    `maxlikec.r:163`, called at `R/phase3.r:34`).
  - Phase 2 is shortened only if every period has at least m = 2 chains
    (`nbrNodes` ≥ 2 × periods): `z$nodeScale <- nodeScaling(m)`, gain × g,
    lengths ÷ g, g = min(√m, 2), as for the method of moments (5.4). With 3
    nodes and 2 periods (2 and 1 chains) the chains are averaged but phase
    2 keeps its length.
  - Not with `phase2imp` (it keeps the history of one chain per period), or
    with `addChainToStore` in phases 1-2. `nbrNodes` ≤ periods is
    unchanged (identical results).
- **Chains, likelihoods, the chain store:** `mlChainsThreaded` returns the
  log likelihood of every iteration (after the MH steps, as `mlPeriod`) and
  the chains, and with `ADDCHAINTOSTORE` stores the chain of every
  iteration in iteration order. So `returnChains`, `lrt` (phase 3 with the
  K chains) and `phase2imp` run in threads.
- **Likelihoods of stored chains** (`chainLoglikThreaded`,
  `src/siena07models.cpp:2413`; `getLikelihoods`, `R/maxlikec.r:422`, and
  `chainProbabilitiesByGroup`, 380): one call for all rows and stored-chain
  indices, in threads; no random numbers, so identical to the serial calls.
- **Phase 3 with `lrt`** (`R/phase3.r`): the log likelihoods per iteration
  and `myfra` are recorded as in the serial branch.

### 5.6 PSOCK cluster given in `cl`: chunked phase 3 (`simstats0cChunk`, `R/simstatsc.r:164`; `R/phase3.r:878`)
- Each worker runs up to 25 phase 3 simulations per `clusterCall` instead
  of one; the master buffers them and takes one per iteration.
  Bit-identical: each worker's L'Ecuyer stream is used in the same order.
- Not for finite differences, ML, `thetaFromFile`, `lrt` or phase 1.
- s50, 4 nodes, n3 = 4000: round trips 1066 → 106, phase 3 3.77 s →
  2.68 s.
- Side effect: `writefreq` is set from the time between iterations 2 and
  11, which buffering makes almost zero, so fewer progress lines in batch
  mode.

---

## 6. Estimation code in R (not parallel)

### 6.1 `returnDeps = k` (`R/initializeFRAN.r:20-35`, 1002; `R/phase3.r:58-110, 696, 919, 947`)
- `returnDeps` (of `siena07` and `siena`) takes `FALSE`, `TRUE`, or a whole
  number k ≥ 0: the simulated dependent variables of only k phase 3
  iterations, `ceiling(i * n3 / k)`, i = 1..k (spread over the chains for
  ML). `0` is `FALSE`, `k ≥ n3` is `TRUE`; anything else is an error.
- All simulations run as with `TRUE`; the others are dropped as their batch
  is consumed, and the unused slots are removed at the end (`sims` has k
  elements in order; `sienaGOF` uses them). Memory grows with k instead of
  n3 (s50: 0.1 MB instead of 1.0 MB for k = n3/10).
- Asking C++ for the variables of the kept iterations only would change
  the ML rate scores (potential bug 5a), so it is not done.
- Documented in `man/siena.Rd` (argument and `sims`) and
  `man/simstats0c.Rd`.

### 6.2 `reformatDerivs` (`R/maxlikec.r:267`)
- The ML derivative matrix was formed with S4 `Matrix` arithmetic, two
  operations per period and variable. The sums are now in base matrices, in
  the same order, converted once at the end by the same Matrix operation on
  the same zero matrix, so the class (`dsyMatrix` or `dsCMatrix`, chosen by
  size) is as before.
- `identical()` to the old result on 840 random inputs (2-24 parameters,
  1-2 variables, 1-3 periods, `byWave`, NA, NaN, zero blocks); about 3×
  faster. Also removes the warning "implicit list embedding of S4 objects
  is deprecated" with `byWave`.

### 6.3 ML with `lrt = TRUE` stopped at the end of phase 3 (`R/phase3.r:486`)
- `.Call("clearStoredChains", ...)` named the routine by a string, which
  `R_forceSymbols` (`src/init.cpp`) does not allow: every ML estimation with
  `lrt = TRUE` stopped with `"clearStoredChains" not available for
  .Call()`, also in 1.6.14. Now `C_clearStoredChains` with the same
  arguments. A crash only.

### 6.4 Other
- `R/effectsDocumentation.r:124`: `class(x) == "character"` tested an
  `all.equal` result; now `!isTRUE(x)`.
- Removed dead code: the `byGroup` / `onlyLoglik` arguments and branches of
  `maxlikec`, `mlPeriod` (13 arguments now) and `initializeFRAN` (used only
  by multiSiena's old MCMC code, which has its own entry points now, 7.2);
  `doMLModel` (`R/maxlikec.r:251`) without `byGroup`, `thetaMat`,
  `onlyLoglik`; `man/simstats0c.Rd` accordingly.
- `R/phase2.r:543`: the table printed when a parameter leaves `thetaBound`
  marked the parameters with `abs(z$theta > z$thetaBound)`, i.e. only large
  positive ones; now `abs(z$theta) > z$thetaBound`. Message only (the stop
  itself already used `abs`). Checked: s50, density −2.44 with bound 2.3
  is now marked, unmarked in 1.6.14.

---

## 7. Bayesian estimation (`multi_siena`)

### 7.1 multiSiena 1.2.40 is part of RSiena
- R files copied: `R/multi_siena.r`, `R/bayesTest.r`, `R/multiprint.r`,
  `R/multiGOF.r`, `R/set_mcmc.r` (in `multiprint.r` the duplicate of
  `shortBayesResults` removed). multiSiena's other R files are older copies
  of RSiena files, and its `src/` is a copy of RSiena's C++ code; neither is
  used.
- `NAMESPACE`: exports `multi_siena`, `multi_glue`, `set_algorithm_mcmc`,
  `extract_sienaBayesFit`, `extract_posteriorMeans`, `plotPostMeansMDS`,
  `multi_siena_table`, `shortBayesResults`; S3 methods `print`, `summary`,
  `simulate`, `test_parameter` for `sienaBayesFit`,
  `print.summary.sienaBayesFit`, `print` / `plot` for `multipleBayesTest`;
  imports `cov.rob`, `cov.trob`, `cov.mcd`, `isoMDS` (MASS; `isoMDS` was
  missing in multiSiena) and `simulate` (stats).
- `man/`: `bayesTest.Rd` (without the `test_parameter` alias, which RSiena
  documents), `extract_sienaBayes.Rd`, `multi_siena.Rd`,
  `print.bayesTest.Rd`, `print.sienaBayesFit.Rd`, `smallNetworks.Rd`,
  `simulate.sienaBayesFit.Rd`; `data/smallNetworks.rda`;
  `tests/multiSiena.R` and its `.Rout.save`.

### 7.2 Speed and threads (identical results to the integration)
- **C++** (`src/siena07models.cpp`): `bayesChainSteps` (2055) does the MH
  steps of the chains of all groups and periods in one call, without scores
  or derivatives (the Bayesian code uses only the acceptance counts);
  `bayesLoglik` (2180) the log likelihoods of all stored chains, optionally
  with scores; `bayesCopyChains` (2269). Rows are built by `buildBayesRows`
  (421; each row's simulation keeps its group's parameters and basic
  rates), stored chains are addressed by `bayesChainIndex` (502) /
  `bayesReplaceChain` (526).
- **R** (`R/multi_siena.r`): `bayesChainSteps` (3620), `bayesChainStepsAll`
  (3637), `bayesLoglik` (3656), `bayesScores` (3672, replaces
  `getProbabilitiesFromC(z, getScores = TRUE)[[2]]`); log likelihoods
  cached (`currentLoglik` 1381, `keepLoglik` 1398): 3 instead of 4 calls
  per MCMC step.
- **`nbrNodes >= 2`** (`bayesThreads`, 3601): the rows run in threads, one
  stream per row, reproducible. In multiSiena it stopped with "subscript out
  of bounds" (bug 9).
- Serially ×1.45 faster than multiSiena with the same Markov chain (9.5).
- **Groupwise initialization with `nbrNodes`** (`initializeBayes`,
  `R/multi_siena.r:3112-3129`): the per-group `siena()` calls (the
  Robbins–Monro subphase with `initgainGroupwise > 0`, and phase 3 with
  n3 = 500 for every group, in both the default and the `initML` branch)
  now get `nbrNodes` and `clusterType`, as the global start-up calls
  (2706, 2725) already did. Before, this step ran single-threaded and took
  most of the initialization time with many or large groups (about 20–40
  min per group of 200–400 actors with an ML model). Results change only
  within the Monte Carlo error of phase 3 (other random streams), which
  feeds only the proposal covariances.

### 7.3 Sampler (results change within MCMC error)
- **Scale factors** adapted by Robbins–Monro during prewarming and warming
  (`adaptScaleFactors`, 1183): factor × exp(gain × (acceptance probability −
  `targetMHProb`)), gain 1/(n+1)^0.6, for each group, eta and the shift;
  fixed in the main phase. Default `nImproveMH = 0` (`R/set_mcmc.r:14`);
  `improveMH` had taken 57% of the MCMC time with discarded draws.
- **Proposal covariances from the warming draws** (Haario et al. 2001;
  `collectDraws` 1215, `updateProposalCov` 1264): pooled within the chains
  of an ADS population, shrunk towards the previous matrix, at the middle of
  warming.
- **Joint shift** of mu and all theta_j (`sampleShift`, 1106;
  `shiftPossible` 1091): theta_j − mu unchanged, accepted on the likelihoods
  and the prior of mu. Helps mu of the rate, the slowest parameter.
- **Cholesky draws** (`cholSafe` 3757, `rmvnormChol` 3777,
  `setProposalChol` 1345) instead of `mvrnorm`: no sign flips of
  eigenvectors from last-bit differences, which had changed the paths.
- **Rates on the log scale** with the Jacobian (`rateMaskOf` 1062,
  `moveCoordinates` 1075, `toProposalScale` 1083, `proposalToLogRates`
  1355); the truncation at 0.01 (not a symmetric step) is gone. This also
  fixes potential bug 17 (`nSampRates >= 1` doubled the non-rate
  parameters in the proposal).
- **The chains use the current parameters** (`cycleIteration`, 336;
  potential bug 12): before, the parameters of the start of the cycle, up to
  `nrunMH − 1` updates old.
- Effect (model S, 4 threads): ESS per minute ×1.9 (median) and ×2.2 (the
  slowest parameter, mostly mu of the rate) against the sampler before; posterior means within Monte Carlo
  error (10.2).

### 7.4 Adaptive direction sampling, optional (`set_algorithm_mcmc(adsChains = K)`, `R/set_mcmc.r:22-52`)
- K ≥ 4 runs a population of K chains (as Bergm; differential evolution, ter
  Braak 2006). Each chain makes the usual steps and a proposal
  theta + γ(theta_a − theta_b) + e for each group and for eta, with a, b
  from the other half of the population (blocked scheme). γ =
  2.38/√(2d) × a factor adapted during warming, then fixed;
  `adsGammaRandom` jitters it in [0.5, 1.5]. Default `adsChains = 1`: the
  usual sampler.
- `adsStart` (506), `adsTuned` (641), `adsGammaDraw` (661), `MCMCcycleADS`
  (673; all chains in one threaded call through the per-simulation basic
  rates), `adsMove` (716), `adsStepMember` (753), `adsStack` (602: results
  of all chains stacked, so print, summary and tests use all of them).
- `prevBayes` continues a population (its final states and γ factors), or
  starts one from a usual run (perturbations from its posterior covariance).

### 7.5 Groups with different numbers of periods (latent rates)
- Before: stop "Not all groups have the same number of periods".
- The groupwise vector has the rates of the group with the most periods
  (`bayesRefGroup` 3701), matched by dependent variable and period
  (`bayesGroupSlots` 3712, `bayesGroupParameters` 3722, `bayesRateMap`
  3741). For a group with fewer periods the rates of its missing periods are
  latent, drawn by Gibbs from their conditional normal (`sampleLatent`,
  1508). They have no likelihood, so the posterior of everything else is
  that of the model without those periods.
- One period per group: identical to before. Print, summary,
  `extract_posteriorMeans`, `test_parameter`, `simulate`, ADS, `prevBayes`,
  `multi_glue` and `multiGOF` handle it.

### 7.6 Bugs fixed (numbered as the potential bugs, section 12, and in `dev/STATE_robert.md`)
| # | what was wrong | fix |
|---|---|---|
| 10 | `prevBayes` stopped ("object 'endPhase1' not found") | computed for both branches; crash only |
| 12 | chains ran with stale parameters | 7.3; results change within MCMC error |
| 17 | `nSampRates >= 1` doubled the non-rate values in the proposal | 7.3 (log-rate rewrite) |
| 18 | `sampleMuSigma` (1418) read the rates column by column in blocks of nGroup, mixing groups and periods when groups have ≥ 2 periods | `Thetas <- t(bayesGroupParameters(z))[varyingSelection(), ]`; results change for ≥ 2 periods |
| 19 | rates paired period-major with variable-major columns: print / summary showed rates of the wrong variable / period, start rates truncated at another rate's bound (≥ 2 variables and ≥ 2 periods) | `bayesRateMap` everywhere |
| 20 | `summary` with `priorSigEta` stopped (`x$priorPrecEta`) | `priorInfoEta` |
| 21 | `priorSigEta` with one non-varying effect stopped (1 × 1 submatrix dropped) | explicit position |
| 22 | `multi_glue` with `priorRatesFromData = 2` stopped (`z1$rates`) | `ratesInVarying` |
| 23 | `getNames`: `length(x <= 1)` dropped " (period 1)" | `length(x) <= 1` (labels only) |
| 24 | `priorMu` length check used group 2, prior positions group 1 | the reference group |
| — | `acceptsEta <<-` wrote into the global environment | local |
| — | with `incidentalBasicRates = TRUE` no `priorMu` / `priorSigma` was accepted: the first check (`R/multi_siena.r:2491`) counted the rates, the second (`p1`) did not | the first check leaves out the rates (2498); error only |
| — | `print(effects, includeRandoms = TRUE)` gave the number of rates of group 2 for the dimensions of `priorMu` | the group with the most rates, as `multi_siena` (`R/effectsMethods.r:295`); message only |

### 7.7 `get_priors(effects, incidentalBasicRates = FALSE)` (`R/get_priors.r:60`; `man/get_priors.Rd`; exported)
- Returns the prior arguments of `multi_siena` as a list (`priorMu`,
  `priorSigma`, `priorDf`, `priorKappa`, `priorMeanEta`, `priorSigEta`,
  `priorRatesFromData`), each with the dimensions `multi_siena` requires for
  the effects object and every element named after its effect, filled with
  the defaults, so that the user can change them by name and pass the list
  with `do.call(multi_siena, c(list(...), priors))`.
- Where each effect goes follows `initializeBayes`: `priorMu` /
  `priorSigma` hold the basic rates of the group with the most periods
  (unless fixed or incidental) and the included `random = TRUE` effects, in
  the order of the effects object; `priorMeanEta` / `priorSigEta` the
  included non-random non-rate effects; `fix = TRUE` effects have no prior.
- Names (`priorLabels`, 17): variable . shortName [. interaction1]
  [. interaction2] [. parm if not 0] [. type if not eval]; rates
  variable.Rate.period<k>; interactions by their components joined by
  `:` (looked up in the whole effects object, as they need not be
  included). Only the included rows are labelled.
- Defaults are `multi_siena`'s own (`priorSigEta` `NA`: the constant prior),
  so the unchanged list gives the same chains as no prior arguments
  (checked: `ThinParameters` and `ThinPosteriorMu` identical). Changed
  priors by name are accepted; two dependent variables with groups of 2, 1
  and 2 periods give 7 randomly varying and 5 eta entries, as
  `multi_siena` requires; `incidentalBasicRates = TRUE` runs.

---

## 8. Build, documentation and tests
- `src/Makevars.win` removed from the index (it is generated by
  `configure.win` and listed in `.gitignore`; the committed copy was stale).
- `.Rbuildignore`: `^dev$`. `.gitignore`: `dev/verify/lib_*/`.
- `man/siena.Rd`: `returnDeps` (6.1); otherwise as in 1.6.14.
  `man/simstats0c.Rd`: `returnDeps`, `byGroup` / `onlyLoglik` removed.
  `man/multi_siena.Rd`: `nbrNodes` as threads, the sampler (7.3), ADS, and
  different numbers of periods. Other Bayesian help pages as in 7.1.
- `tests/newparallel.R` / `.Rout.save`: as in 1.6.14; the output matches
  apart from the R version and timing lines. `tests/multiSiena.Rout.save`:
  made with this branch.
- Header changes need `R CMD INSTALL --preclean`: without it, files that
  include a changed header are not recompiled (stale objects gave an access
  violation once).

---

## 9. Verification

### 9.1 How
- **References:** `dev/verify/baseline_v2.rds` (the original package,
  library `dev/verify/lib_baseline`, built from `git archive 2c36ea4`; run
  twice, identical, including the parallel runs) and
  `dev/verify/dev_step14_v2.rds` (this branch serially before the thread
  code; identical to the baseline except ex4, CLOSE). For `multi_siena`:
  `dev/verify/multi_base_1.2.40.rds` (multiSiena 1.2.40, library
  `dev/verify/lib_multi_baseline`) and `dev/verify/multi_dev_plain.rds`
  (this branch with the unchanged integration).
- **`run_examples.R <lib> <out.rds>`:** the examples of `?siena07` (ex1-ex5:
  conditional, unconditional, continuous behaviour, ML with missing data)
  and x6 (s50 network + behaviour), x7 (s50 ML), x8 (`nbrNodes = 2`), x9
  (2 nodes, finite differences), x10 (undirected, model type BFORCE);
  nsub 4, n3 1000, n2start 100 (x7 n3 500; x9 nsub 3, n3 300). Saves theta,
  se, covtheta, tconv, sf, sf2, dfra, scores, sims.
- **`compare.R a.rds b.rds`:** IDENTICAL (all fields within 1e-10), CLOSE
  (theta / se / rate within 0.005) or DIFFERS, per run.
- Further scripts, each comparing the old and new build or two settings:
  `ml_check.R` (3 ML models: 2 waves transTrip + inPop; 60 missing ties;
  network + behaviour), `effects_identity.R` (5 groups of models in which
  every changed effect has parameter ±0.1: covariate with missing values,
  changing covariate, behaviour as covariate, two networks, dyadic
  covariate, user interactions), `missing_check.R` (missing and structural
  ties, a covariate rate effect), `cov_effects_check.R`,
  `returndeps_check.R`, `nodes_check.R`, `nodes_many.R`,
  `threads_options.R`, `ml_prml2_check.R`, `ml_groups_check.R`; the
  Bayesian ones in 9.5.

### 9.2 Serial results (no `nbrNodes`)
- `run_examples.R`: 9 runs IDENTICAL to the baseline, ex4 CLOSE (theta
  3e-13, se 7e-12; `fastExp`).
- `ml_check.R`, `effects_identity.R`, `missing_check.R`,
  `cov_effects_check.R`: IDENTICAL between the build before and after each
  change (except the two effect fixes, section 4).
- `bench_large.R` (n = 300, 14 network and 2 behaviour effects; also with
  the covariate and triad effect sets): theta within 3e-15, se within 6e-13
  of the baseline.
- The effect checker (11.1): batched and single-alter contributions equal
  for every effect.
- `tests/newparallel.R`: output as its `.Rout.save` apart from the R
  version and timing lines.
- s50 benchmark (10.1): theta of all serial runs identical to the original
  (3 decimals printed).

### 9.3 `nbrNodes`, method of moments
- Reproducible: the same seed gives identical results; for a given
  `nbrNodes`, results do not depend on the number of threads actually used.
- Against serial (`nodes_check.R`, s50 network + behaviour, n3 = 1000), max
  |Δθ|/se: 0.09 (4 nodes), 0.10 (8), 0.13 (16), 0.13 (24), PSOCK 4 0.15;
  serial with another seed 0.18. So the differences are those of a change of
  seed.
- Convergence (`nodes_many.R`, 4 seeds each, reference serial n3 = 4000):
  tconv.max 0.12-0.24 (2 nodes), 0.14-0.36 (4), 0.15-0.26 (8), 0.10-0.15
  (16), 0.11-0.17 (24); max |Δθ|/se ≤ 0.16.
- `returnDeps`: the same structure as serial (mean simulated ties 115.8
  against 115.8); `sienaGOF` works.
- Finite differences in threads (`threads_options.R`, network + behaviour):
  max |Δθ|/se against serial 0.093 (2 nodes), 0.204 (4), PSOCK 2 0.191,
  serial with another seed 0.155.
- `returnChains` / `returnChangeContributions`: the same structure as serial
  (groups, periods, kinds of ministeps and of change-contribution matrices,
  attributes); `interpret_size_dynamics` works.
- `returnDeps = k` (`returndeps_check.R`, serial, 4 nodes, PSOCK, ML serial
  and with 4 nodes): estimates with k identical to `TRUE`; the kept `sims`
  identical to the corresponding ones of `TRUE`; invalid values give an
  error.

### 9.4 `nbrNodes`, maximum likelihood
- Reproducible; 2 and 8 threads give identical results for the same
  `nbrNodes`.
- Phase 3 chains (s50, transTrip + inPop, n3 = 1000, seeds 11-14):

| | se(rate) over 4 seeds | var(rate score) | lag-1 acf of rate score |
|---|---|---|---|
| serial (one chain) | 0.75, 1.61, 0.79, 0.75 | 6.40-7.57 | 0.36-0.43 |
| threads, 8 chains | 0.74, 0.87, 0.82, 0.97 | 6.31-7.24 | 0.01-0.11 |

  The other standard errors agree to about 10%.
- Theta against serial (s50, 3 waves, nsub 3, n3 1000, 3 seeds): the ranges
  overlap (rates 6.0-6.6 and 5.0-5.4 with se 0.6-0.9; others within
  0.03).
- Extra chains with more nodes than periods (s50, 2 periods; 4 nodes = 2
  chains per period, phase 2 shortened by √2; 5 seeds against one chain per
  period): mean theta differences 0.054 and 0.041 for the rates (se ≈ 0.7),
  at most 0.006 for the others; across-seed sd 0.10 / 0.11 against
  0.16 / 0.09 (rates), 0.007-0.011 against 0.005-0.027 (others); tconv.max
  0.19-0.35 against 0.08-0.42. `nbrNodes` = 2 (one chain per period):
  identical to before. 3 nodes (2 and 1 chains, no shortening) works;
  `returnChains`, `lrt` and `phase2imp` run with 4 nodes; two groups
  (4 group-periods) with 6 nodes (2, 1, 1, 2 chains) and with 4 nodes (one chain each) both run, theta within 0.4 (rates) and 0.03 (others) of each other (n3 = 60).
- `lrt` (n3 = 100, 1 and 2 nodes): 100 log likelihoods, each equal to the one
  recomputed from the stored chain (difference 0); threaded
  `getLikelihoods` identical to serial.
- `phase2imp` (n3 = 50): runs with 2 nodes; theta within 0.86 se of serial.
- `returnChains` with and without `returnDataFrame`: the serial structure.
- `ml_prml2_check.R`, `ml_groups_check.R` (`prML = 2`, as `multi_siena`
  uses): original and this branch agree to 6e-17 / 4e-16 in theta.

### 9.5 Bayesian estimation
- **Integration:** the integrated R code on the original RSiena C++ code
  gives results IDENTICAL to multiSiena 1.2.40 for every case of
  `multi_baseline.R` (A: `tests/estimateSiena.R` with print, summary,
  `shortBayesResults`, `test_parameter`, `extract_posteriorMeans`,
  `simulate`; B: `?multi_siena`, summary, table; E: `storeScores`,
  `multi_glue`); C (`nbrNodes = 2`), D (`prevBayes`), E2 (`storeAll`) stop
  with the same errors. On this branch's C++ code the paths differ in the
  last bits from the start (`fastExp`), which the MCMC amplifies.
- **Speed changes** (7.2): IDENTICAL to the unchanged integration;
  `nbrNodes` 2, 3 and 2 again identical to each other; 3.00 log likelihood
  calls per step instead of 4; C and D now run.
- **Same Markov chain as multiSiena** (`multi_stat_check.R`,
  `multi_fixedstart.R`, `multi_trace.R`): with every `mvrnorm` covariance
  rounded to 1e-10 in both versions, all 666 log likelihood calls agree to
  1.4e-14 and the posteriors over 12 seeds to the 3 decimals printed.
  Without rounding, a difference of 1.2e-14 in a proposal covariance flips
  an eigenvector in `mvrnorm` and the paths diverge.
- **Sampler** (7.3) and ADS: `final_benchmark.R` (10.2), posterior means
  within 2.2 Monte Carlo standard errors and 0.18 posterior sd of the
  original; `ads_rhat.R`, `ads_prevbayes.R` (ALL OK),
  `ads_stacked_check.R` (144 comparisons of stacked against member-by-member
  log likelihoods, difference 0).
- **Different numbers of periods** (`multi_periods.R`): reference group,
  NA exactly at the missing periods, latent rates only there, print /
  summary / extract / tests / simulate, ADS, `prevBayes`, `multi_glue`,
  priors given, every rate column paired with its own variable and period:
  ALL OK with 1 and 2 threads. One period per group: identical to before.
- `tests/multiSiena.R`: as its `.Rout.save` apart from the timing.

---

## 10. Benchmarks

All benchmarks: 6 December 2026, one sequence of runs, the original and
this branch alternating, on the machine of 10.4 with the CPU speed
recorded. Times are elapsed (wall clock).

### 10.1 `siena07` on s50 (`dev/verify/bench_s50.R`; default algorithm, nsub 4, n3 1000; 3 waves; mean of 3 reps, seeds 1001-1003)
- Models: MoM network (default effects + transTrip), MoM network +
  behaviour (drink: egoX, altX, simX, avAlt), ML network.
- The 3 reps of a configuration differ by at most 4% (range in brackets).

| model | `nbrNodes` | original 1.6.14 | this branch | factor |
|---|---|---|---|---|
| MoM network | 1 | 4.23 s (4.02-4.37) | 1.93 s (1.84-1.98) | ×2.2 |
| MoM network + behaviour | 1 | 12.40 s (12.17-12.53) | 4.66 s (4.55-4.78) | ×2.7 |
| ML network | 1 | 390.6 s (385.7-400.0) | 153.7 s (152.8-155.3) | ×2.5 |
| MoM network | 4 | 2.96 s (PSOCK) | 0.91 s | ×3.3 |
| MoM network + behaviour | 4 | 8.22 s (PSOCK) | 2.80 s | ×2.9 |
| ML network | 2 | 232.3 s (PSOCK) | 86.8 s | ×2.7 |
| ML network | 4 | stops ("Not enough observations to use the nodes") | 61.2 s (60.7-61.9), 2 chains per period in phases 1-2 (5.5) | |

- Serial theta identical to the original in every rep (3 decimals
  printed).
- With 4 nodes the method of moments runs about twice the phase 2
  simulations of the original rule (5.4).
- ML with 4 nodes and the extra chains of 5.5: 61.2 s against 86.8 s with
  2 nodes (one chain per period).
- Against the original serial run, 4 nodes are ×4.6 (network), ×4.4
  (network + behaviour) and ×6.4 (ML) faster; that mixes code speed and
  cores.
- Theta with `nbrNodes`: differences of the 3-rep means at most 0.03 (MoM)
  and 0.19 (ML rates, se ≈ 0.7).
- Where the time goes now: `.Call` is 71% (network), 82% (network +
  behaviour) and 98-99% (ML) of the R profile.

### 10.2 `multi_siena` (`dev/verify/final_benchmark.R`; model S: 6 groups of 25 actors, random density, reciprocity, transitive triplets, fixed egoX; nmain 150 per chain; seeds 0, 10, 20; all run at the same time, at most 24 threads; means over the seeds)

| configuration | threads | time (min) | max R-hat | min ESS/min | median ESS/min |
|---|---|---|---|---|---|
| multiSiena 1.2.40 | 1 | 26.1 | 1.12 | 1.2 | 9.7 |
| this branch, 4 usual runs | 1 | 12.4 | 1.05 | 6.1 | 25.0 |
| this branch, 4 usual runs | 4 | 4.9 | 1.04 | 21.6 | 68.8 |
| this branch, ADS K = 4 | 4 | 4.8 | 1.02 | 31.6 | 85.0 |

- multiSiena could not use `nbrNodes` (bug 9), so the equal-core comparison
  is the serial row: ×2.1 in time, ×5.0 in minimum ESS per minute. With 4
  threads: ×5.4 in time, ×17 (usual runs) and ×26 (ADS) in minimum ESS per
  minute.
- Posterior means within 2.2 Monte Carlo standard errors and 0.18
  posterior sd of the original.
- ESS is rstan's `ess_bulk`; "min" is the slowest parameter, mostly mu of
  the rate.

### 10.3 Larger networks and specific effects (serial, n = 300, `bench_large.R`, nsub 1, n3 = 200; mean of 3 reps)

| model | original 1.6.14 | this branch | factor |
|---|---|---|---|
| 14 network + 2 behaviour effects | 50.3 s | 9.1 s | ×5.5 |
| + covariate degree effects inPopX, outActX, egoXaltX, simRecipX (covariate access and tie sums, 3.4) | 64.8 s | 11.1 s | ×5.9 |
| + triad and distance-2 covariate effects (tables and ego parts, 3.4) | 137.0 s | 15.6 s | ×8.8 |

- Theta within 3e-15 and se within 6e-13 of the original; reps within 3%.
- Compiler flags (an experiment; the Makevars are unchanged):
  `-O3 -march=native` gives a further 8-9%, with profile-guided
  optimisation 12-17%; not usable for CRAN binaries.

### 10.4 Test machine and conditions
- ASUS TUF Gaming F16 laptop: Intel Core i7-14650HX (8 performance and 8
  efficiency cores, 24 threads, base 2.2 GHz, turbo up to 5.2 GHz), 32 GB
  RAM, mains power; Windows 11 Home, power plan "Turbo".
- R 4.6.2 (ucrt), Rtools45 (gcc 14.3.0), the package's default flags
  (`-O2`), both versions built the same way (`dev/verify/lib_baseline`:
  RSiena 1.6.14 at `2c36ea4`; `dev/verify/lib_dev`: this branch).
- CPU speed sampled every 2 s (Windows counter `% Processor Performance`,
  weighted by the load of each logical core): a single busy core at about
  5.1 GHz; the busy cores averaged 3.1-4.4 GHz per s50 run, 2.7-3.6 GHz per
  `bench_large` run and 4.4 GHz over the Bayes benchmark, with no
  systematic difference between the original and this branch.
- The same runs in a power-saving state of the machine (every core at
  about 1.5 GHz, the work on efficiency cores) took 1.5 to 7 times as long,
  by different amounts for different code; for example the original's s50
  network run took 31.7 s and this branch's network + behaviour run
  31.7 s. Such runs are not usable for comparisons. The tables above were
  measured at full speed and reproduce an earlier measurement
  (4 December) within 4%.
- Driver: each run is a separate `Rscript` call with `R_LIBS` set to the
  library under test (so PSOCK workers load the same build);
  `bench_s50.R`'s 6th argument `firstRep` lets single reps of the two
  versions alternate.

---

## 11. Development tools in `dev/verify`

### 11.1 Effect checker (`checkEffectContributions`, `src/siena07models.cpp:2579`; driver `effects_check.R`)
- A `.Call` entry point not used by the estimation. On a rich data set (s50
  friendship, a second network, two behaviours, centred, uncentred,
  non-integer and changing covariates, dyadic covariates) it takes every
  evaluation effect of the network and the behaviour (1313), changes the
  state at random, and checks per effect and ego against all alters:
  - batched = single-alter contribution, exactly;
  - (A) the contribution of i→j is the same with and without the tie
    (behaviour: c(z, +1) = −c(z+1, −1));
  - (B) path independence: D(x, j) + D(x^j, k) = D(x, k) + D(x^k, j);
  - the contribution equals the change of the effect's own actor statistic
    (informational).
- Results: batched code 0 mismatches; 37 effects differ from their actor
  statistic by design; the (A)/(B) failures are the documented elementary
  effects, the settings effects, and the cases of section 12.

### 11.2 `bugs_repro.R`
Reproduces every potential bug of section 12 with the unchanged RSiena
1.6.14 (and multiSiena 1.2.40 for 9-14), using only their own functions:
```
Rscript dev/verify/bugs_repro.R <lib with RSiena 1.6.14> [<lib with multiSiena 1.2.40>]
```
`RSiena:::getChangeContributions` gives the contributions the simulation
uses; the change of s_i comes from the C++ actor statistics (data whose
second observation is the first with and without the tie i→j), or for
behaviour from the manual's formula, first checked against the C++
statistic. Controls (density, transTrip, inPop) agree on all toggles. Every
listed bug prints "BUG REPRODUCED". `dev/STATE_robert.md` section 8 explains
the output.

---

## 12. Potential bugs (found, not changed)

These are in the original code. They are not changed, because fixing them
changes results; they are for the maintainers. "Contribution" is what the
simulation uses for a change, s_i the effect as the manual defines it. The
numbers are kept stable (`bugs_repro.R` and `dev/STATE_robert.md` use
them); the bugs that were fixed are in sections 4, 6.3 and 7.6.

### A. Clear bugs (the code does not do what its statistic and the manual say)

1. **totSim, totSimPopAlt: centring constant in the change contribution**
   (`src/model/effects/SimilarityEffect.cpp:158-161`,
   `calculateChangeContribution`). The term x_i+ · mean-similarity of
   s_i = Σ_j x_ij (sim_ij − mean) does not depend on z_i, so it cancels in
   s_i(z_i + d) − s_i(z_i); the code subtracts it anyway, so every step gets
   an extra −x_i+ · mean-similarity (6.07 in the check; up and down give
   12.1 instead of 0). avSim is correct. *Suggested fix:* delete lines
   158-161 (the centring in `egoStatistic`, line 232, is right).
2. **avSimPopAlt, totSimPopAlt: "equal" alters counted as "higher"**
   (`NetworkDependentBehaviorEffect.cpp:387`, `computeOutRow`): the in-degree
   of an alter with ego's value goes to `lnumberAlterHigherPop`;
   `lnumberAlterEqualPop` is never incremented. *Suggested fix:*
   `lnumberAlterEqualPop[i] += pNetwork->inDegree(j);`.
3. **avAltPop, totAltPop: wrong sign for down steps**
   (`AverageAlterEffect.cpp:63-90`, popularity branch): starts at
   `totalAlterValue(actor)` and never multiplies by `difference`, so up and
   down steps get the same sign (ratio contribution / change about −1.1
   instead of 1). *Suggested fix:* start at 0 and multiply the sum by
   `difference`.
4. **avXAltDist2 family (8 effects): ego's behaviour subtracted from a
   covariate total** (`AltersDist2CovariateAverageEffect.cpp:73`,
   `AltersInDist2CovariateAverageEffect.cpp:74`): to exclude ego from alter
   j's total of V the code subtracts `centeredValue(actor)` (ego's
   behaviour) instead of ego's covariate value. *Suggested fix:*
   `covariateValue(actor)`, centred as `totalAlterValue` is.
5. **settingSizeActInv computes log(size)** (`SettingSizeEffect.cpp:36,
   109-119`): parm 0 sets `levalLog`, which is tested before `linv`, so the
   statistic is log(size) while the contribution is 1/(c+1); and
   `1/(size+1)` with `int size` is 0. *Suggested fix:* test `linv` first,
   `1.0/(size+1)`. Unreachable at present because of 15.
5a. **ML with `returnDeps = TRUE`: the rate scores are 0.** `mlPeriod`
   (`src/siena07models.cpp:1422`) calls `gotoLastState()` before `getScores`
   (1474), which resets the variables and the rate scores; the same order in
   `mlChainsThreaded` (1807, 1812). On s50 max |Δθ| 1.41 between
   `returnDeps` TRUE and FALSE. *Suggested fix:* compute the scores first.
15. **No settings model can be specified** (`R/sienaDataCreate.r:1691`):
   `rownames(dts) <- 1:seq_len(dtsn)` with a character `dtsn`; `getEffects`
   stops. *Suggested fix:* `seq_along(dtsn)`.
16. **quad_cc: wrong change contribution** (`QuadraticShapeCcEffect.cpp:42`):
   `(2 * value(actor) - currentMean + difference) * difference` instead of
   `(2 * (value(actor) - currentMean) + difference) * difference`; off by
   d · z̄ (2.88 for s50 drinking).

### B. Questions of definition (code and manual differ; possibly by design)

6. **Alter-function effects evaluated in the current state:** inPopX (off
   by v_i when the tie does not exist, `CovariateDegreeFunction.cpp:66`),
   outActX (contribution W_i, change W_i + (x_i+ + 1) v_j), reciPop,
   reciPopSqrt, simDist2, sameXReciAct, diffXReciAct, homXTransRecTrip,
   toAny, homXOutAct2.
7. **Only part of the change counted** (like transTrip1, but documented as
   evaluation effects): simXTransTrip, crossXOutAct, sameXTransRecTrip,
   diffXTransRecTrip, sameXWClosure, diffXWClosure, from.w.ind.
8. **Small approximations:** quad_cc (besides 16), avAlt_cc, totAlt_cc
   ignore that the current mean moves with z_i (order 1/n); indegAvGroup and
   indegTotGroup did so too, corrected by the merge of `lessLocal-pr` (13.4);
   `constant`: contribution −1 for any change,
   statistic −|z_i − z_i(start)|.

Not bugs (checked): the documented elementary effects (transTrip1/2,
XWX1/2, cl.XWX1/2, gwesp*, the `_ego` effects, inPop_dya, Jin, Jout) and
effects whose target statistic counts configurations differently (e.g.
cycle3 counts each cycle once).

### C. `multi_siena` (in multiSiena 1.2.40)

9. **`nbrNodes >= 2` stopped** ("subscript out of bounds", `parRapply` in
   multiSiena's `maxlikec` / `getProbabilitiesFromC`). Superseded:
   `nbrNodes` runs in threads (7.2).
11. **`storeAll = TRUE` stops** ("subscript out of bounds",
   `R/multi_siena.r:36-42, 80`): `zm$accepts` (nGroup × nrunMH) and
   `z$acceptances` (rows × nGroup) are transposed, and `numberRows` leaves
   out the warming rows. The storage layout must be decided first.
13. **`nwarm <<- 5`, `nmain <<- 5 + nwarm`** (`initializeBayes`, 3398-3399)
   write into the user's global environment; the minimums are never
   applied. Applying them changes results for small `nwarm` / `nmain`.
14. **`browser()`** on error branches (218, 251, 1002) stops a batch run in
   the debugger.
25. **`PartialBayesResult.RData`** is written after phase 2 even with
   `saveFreq = 0` (`savePartial()`, 2323).
26. **The startup estimate may exceed the bound checked right after it:**
   `initializeBayes` estimates with `thetaBound = Inf` (2703, 2722), but the
   next `initializeFRAN` (2018; `R/initializeFRAN.r:372-380`) sets the bound
   to 50 and stops with "thetaBound in the call of siena07 should be set
   higher", which the user cannot pass to `multi_siena`. Seen with ten
   5-actor groups for some seeds (serially 1 and 7; with 2 nodes 2, 3, 42,
   123); also in multiSiena 1.2.40.
- Harmless: `z$priorMu[z$ratesInVarying] <- 2` (2911) runs before
  `ratesInVarying` exists; `multi_glue` tests `z1$anyPriorEta` twice
  (4008).

---

## 13. Upstream branches merged into `robert`

All branches of `stocnet/rsiena` (remote `upstream`) and `RWKrause/rsiena`
(`origin`) were compared with `robert`, so that merging `robert` back
needs no further merges of these branches. A backup of `robert` before
the merges is the local branch `robert-before-upstream-merges`.

### 13.1 `upstream/develop` (RSiena 1.6.15, merge `db4bdd9`)

- Brings the pkgdown website (`pkgdown/`, `vignettes/articles`, README),
  NEWS in the new format and the fixes of 1.6.15.
- Conflicts: `DESCRIPTION` (kept version 1.7), `NEWS.md` (the 1.7 entry in
  the new format, above 1.6.15).
- `pkgdown/_pkgdown.yml`: new section "Bayesian estimation" (multi_siena,
  get_priors, print.sienaBayesFit, extract_sienaBayesFit, bayesTest,
  print.bayesTest, simulate.sienaBayesFit) and `smallNetworks` under Data,
  so that the reference index covers all exported help pages.
- Results: the s50 estimate is identical to before the merge; the tests
  `set_effect.R` and `varcovar.R` pass.

### 13.1a Released RSiena 1.6.15 (tag `v1.6.15`; merge `2ea652f` on `robert`, `9dd5bc3` on `1.7.2`)

`develop` received more commits before 1.6.15 was released (10 December
2026): `combi_sienaFit()`, `write_result(fileName = "")` to the console,
`AC_Moran`/`AC_Geary` without rounding, the pipe-chain checks with
`[[1]]`, `x$nbrNodes` and the class `sienaAlgorithmSettings` of `ans$x`,
and website, README and vignette edits. Conflicts:
- `DESCRIPTION`, `man/RSiena-package.Rd`: kept the version of this branch.
- `NEWS.md`: the 1.6.15 entry takes the released date and additions.
- `R/print01Report.r`, `R/sienaprint.r`, `R/sienautils.r`: kept the
  `deparse1` versions of this branch, which already handle names over
  several lines (what the `[[1]]` of 1.6.15 is for). 1.6.15's
  `sienaDataConstraint` tested `net2[[2]]` (NA for a short name).
- `R/sienatable.r`: this branch's `write_result` (the expression for `x`
  passed on) with 1.6.15's `fileName = ""`; the message "Results for ...
  written to" is not printed for the console.
- `NAMESPACE`: both export lists, and `print.combi_sienaFit`.
- `man/siena.Rd`: 1.6.15's order of the value items, with `seed` added.
- `man/set_effect.Rd`: 1.6.15's title.
- `src/Makevars.win`: stays deleted (the build reads `src/sources.list`;
  1.6.15's list names classes that `lessLocal-pr` removed).
- `tests/newparallel.Rout.save`: regenerated.

### 13.2 `upstream/lessLocal-pr` (new effects, merge `bb9ffa0`)

The new effects are listed in `NEWS.md` (1.7, "Effects (branch
`lessLocal-pr`, merged)"): `actAlt` (+ `_nc`), `_nc` variants of `altX`,
`egoX`, `egoXaltX`, popularity alter, `totInDist2`, `gwInAltDist2`;
`totGwdspFF/FB` (+ `_nc`), `gwdspFFX/FBX` (+ `_nc`), `gwdist2XFF_nc` /
`gwdist2XFB_nc`, `TotalGwInAltDist2NC`, the diffusion-rate effects
`gwdspFFExposure`, `gwdspFBExposure`, `gwdist2FFExposure`,
`gwdist2FBExposure`, and corrected group-level effects. The build now
takes its source files from `src/sources.list` (one file per line;
`configure` / `configure.win` write `Makevars` / `Makevars.win`).

Conflicts, and how they were resolved (keep both: our speed-ups and their
non-centred values):

| file | resolution |
|---|---|
| `src/model/effects/CovariateDependentNetworkEffect.h/.cpp` | our per-period covariate cache (`cacheCovariate`, 143) and inline `value()`; their `uncenteredValue` (214) and `resolvedValue` (253) added |
| `src/model/effects/generic/CovariateNetworkAlterFunction.h/.cpp` | our inline `covvalue()`; their `uncenteredCovvalue` (125) and `resolvedCovvalue` (214) added |
| `src/model/effects/generic/CovariateDistance2NetworkFunction.cpp` | our incremental `computeOutActor` / `computeInActor` (216, 261), which now add `uncenteredCovvalue(j)` when their flag `lnc` is set (233, 278) |
| `src/siena07internals.cpp` | their four new diffusion-rate names (they extended a `strcmp` chain) added to our `diffusionNames` array; the loop bound `nDiffusionNames` (1789) is now computed from the array size, so the list can grow without changing the loop |
| `src/sources.list` | theirs plus `model/effects/WXZXClosureEffect.cpp` (our file); `init.cpp` stays outside the list on purpose (`Makevars.in`: `SOURCES = init.cpp @PKG_SOURCES@`) |
| `DESCRIPTION`, `man/RSiena-package.Rd` | version 1.7, date 2026-12-07 (the help page said 1.6.15) |
| `NEWS.md` | their items under the 1.7 entry |
| `checkEffects.R` | theirs for `indegAvGroup`; both for the `XWX` / `WXX` and `actAlt` lines |
| `.Rbuildignore`, `.gitignore` | union of both |
| `tests/newparallel.Rout.save` | regenerated with the merged build: only the effect numbers shift (new effects) |
| `src/Makevars`, `src/Makevars.win`, `src/src/Makevars` | not tracked: generated by `configure`, and `src/src/Makevars` was committed by mistake upstream |
| `docs/manual/RSiena_Manual.pdf` | ours; the merged `.tex` (their new effects) is fine but the PDF was not rebuilt (TinyTeX here lacks `threeparttablex.sty`) |

**Fixed in their code (crash only):** `EffectFactory.cpp:3111`,
`totDist2_nc`, took the network and covariate names as in the two-network
effect `totDist2W` and stopped R with an access violation (0xC0000005) as
soon as the effect was included. It now uses `variableName()` and
`interactionName1()`, as `totDist2`.

Checks, merged build against the build just before the merge (scripts in
`dev/verify`): `run_examples` (10 runs), `effects_identity`,
`cov_effects_check`, `missing_check`, `ml_check`: all identical.
`tests/newparallel.R`: output equal apart from the effect numbers.
Effect checker (11.1) on all 1433 evaluation effects: see 13.4.

### 13.3 Not merged

| branch | why |
|---|---|
| `upstream/sienaMargins` | work in progress of another developer (sienaMargins, predict, sienaEntropy, sienaRI rewrite; last commit 2026-10-25); based on 1.6.11, not synchronised with `develop` since February; adds Rcpp to Imports / LinkingTo and about 100 MB of test-cache `.rds` files; 19 files conflict (R: `robmon.r`, `siena07.r`, `phase3.r`, `sienaRI.r`; C++: `init.cpp`, `siena07utilities.cpp`). Left to its authors (Christian Steglich, Daniel Gotthardt) to finish first; points for that merge below |
| `upstream/lessLocal` | its commits are all in `lessLocal-pr` |
| `origin/patch-1` | 2024 reformatting of `sienaprint.r`, superseded |
| `origin/tidymodels` | 2021 unfinished `tidy()` stub with tibble / generics dependencies |
| `gh-pages`, `extract-contributions`, `nynke`, `temp-patch`, dependabot branches | nothing that `robert` does not have |

Points found in a trial merge of `sienaMargins` (undone), for its later
merge:

- `interpret_size`: RSiena 1.6.15 (Tom Snijders, September 2026) returns
  class `siena_sizes` with semi-standardised estimates and keeps
  `interpret_size_dynamics` in `sienaRIDynamics.r`; `sienaMargins` rewrote
  `sienaRI.r` around `relativeImportance()` (class `sienaRI`), moved
  `interpret_size` to `interpret_size.R`, deprecated
  `interpret_size_dynamics` and deleted `sienaRIDynamics.r`. The two
  designs have to be reconciled by their authors.
- `coef.sienaFit` / `vcov.sienaFit`: 1.6.15 names by `effectName` and
  returns class `coef_siena`; the post-estimation code
  (`postestimateutils.R`, `test-perturbation.R`) looks parameters up by
  `getNamesFromEffects()` names through `coef()` / `vcov()`.
- `entropy`: `sienaMargins` exports a generic `entropy()`; `sienaRI.r` of
  1.6.15 has an internal `entropy()` with a slightly different count of
  choices (zero probabilities).
- `.Rbuildignore` excludes `^tests/testthat$` (since 1.6.15) but
  `tests/testthat.R` would then run `test_check` without tests.
- `tests/testthat/cache/*.rds` (about 95 MB) and a copy under
  `tests/testthat/tests/` are regenerable fixtures;
  `data/marginal_paper_model_elementary.Rdata` is used nowhere and
  undocumented.
- `src/sources.list` there is in the old one-line format; it needs
  `RcppExports.cpp` and `rcppUtilities.cpp` added to the new list. The
  Rcpp routines need `useDynLib` without `.fixes` and `"C_"#name`
  registration in `init.cpp`, as in that branch.
- `phase3.r`: our version already keeps chains and change contributions
  with several nodes (threads); `robmon.r` there names `theta`, `se`,
  `covtheta` and `rate` by `getNamesFromEffects()`.

### 13.4 Effect checker after the merges

`effects_check.R` (11.1) on the merged build, all 1433 evaluation effects
of the test data (fr, w2, drink, smoke with covariates x, xu, z, sm, dyad,
vd), compared with the run before the merges (1306 effects):

- No crash (after the `totDist2_nc` fix) and no batch mismatch.
- The 124 new effects (`_nc` variants, `gwdspFFX/FBX`, `gwdist2XFF/FB_nc`,
  group-level `_noEgo` / `_nc` / `outdeg*Group`, `actAlt`, `totActAlt`,
  `totGwdspFF/FB`, `totGwdist2FF/FBAlt_nc`) are all change statistics:
  their contributions equal the change of their actor statistic.
- No effect checked before is flagged now that was not flagged before.
- indegAvGroup and indegTotGroup (fr and w2), flagged before as small
  approximations (12, B.8), are now exact: their correction in
  `lessLocal-pr` changes their results.
- 11 effects cannot run with this data (outXMore and
  homXOutAct2 need a parameter or covariate that the test data do not
  give; avAlt.2M.tie with parameter 3).

## 14. localML with alter-local effects (1.7.0)

`localML = TRUE` (ML) updates after a tie flip i -> j only the choice
probabilities of the egos near i or j; it required all effects to be local.

- `initializeFRAN` gives each effect a locality: 2 local (column `local` of
  `allEffects`), 1 alter-local (list `alterLocalEffects`; one directed
  one-mode network only), 0 non-local (error, as before). An interaction
  takes the lowest locality of its parts. `z$localML` becomes 1 (only local)
  or 2 (also alter-local) and `Model::localML(int)` stores it
  (`localMLSparse()` for 2).
- Alter-local effects (inPop, outPop, reciPop, the four assortativity
  effects, balance, inStructEq, nbrDist2, sharedPop, gwdspFF/FB,
  cycle4, Jin/Jout, anti-isolate and in2Plus/in3Plus, inPopX/outPopX,
  distance-2 covariate effects, sameXInPop, diffXInPop, sameXCycle4,
  sameInXCycle4 and others): for an ego k away from the flip, only the logits
  of alters i and j change. `MLSimulation::alterLocalChoiceProbability`
  updates k's probabilities from these two logits
  (`NetworkVariable::tieFlipLogits`) instead of recomputing all alters.
- `allEffects.csv`: more effects marked local (ego/alter/similarity/
  difference covariate effects and their reciprocity, activity, transitive
  triplet variants; gwespFF/FB/BF/BB/RR; outThreshold, outThreshold2;
  degree-difference effects; inActX, outActX; XWX and others).
- Checked in a test build that computed every update also in full (several
  million ministeps per effect, chains of s50): alter-local updates agree
  to 1e-14 for every effect in the list, local skips are exact (difference
  0) for every effect marked local. avDeg failed the alter-local check
  (0.016) and is not in the list.
- `MLSimulation`: a ministep that was not deleted (leak) is deleted.
- `runMLSteps` (`siena07models.cpp`) skips `updateProbabilities` when no
  scores are needed and then goes to the last state of the chain.

## 15. Faster chain likelihood and simulation (1.7.0)

### 15.1 Chain likelihood cache (implemented, measured, removed)

Idea: with simple rates the log likelihood of a chain is the sum over
ministeps of `theta . x_chosen - log sum_k exp(theta . x_k)` plus a rate
part; the contributions `x_k` depend on the chain, not on `theta`. Store
them once per chain and compute the likelihood for new `theta` by
matrix-vector products instead of `runEpoch` + `calculateLikelihood`.

Implemented (`ChainLikelihoodCache`, recorded during `updateProbabilities`
via `DependentVariable::recordChoice`, attached to the stored chain,
checked by a fingerprint of the ministeps, 2 GiB budget, self-check
against the full computation; used by `bayesLoglik`,
`chainLoglikThreaded`, `getChainProbabilities` without scores). Correct:
with every cached value also computed in full (s50 groups, behaviour,
two-mode, missing data, `multi_baseline.R`) no difference above 1e-8.

Measured in `multi_siena` (6 groups of 25 or 50 actors, serial, nmain 5,
instrumented build):

| | S (n = 25) | M (n = 50) |
|---|---|---|
| likelihood evaluations / chain state | 4 (3 hits, 1 record) | 4 |
| full evaluation, per call | 105 us | 400 us |
| cache hit, per call | 86 us | 445 us |
| recording, per call | 230 us | 1060 us |
| all evaluations, share of run time | 6% | 3% |
| run time without / with cache | 13.7 / 13.8 s | 114.0 / 115.5 s |

A hit is hardly cheaper than the full computation, which reuses the
effects' incremental caches and costs about one exp per option, as the
cache does; and evaluations are a few percent of the run time: the MH
steps on the chains (`bayesChainSteps`) take the rest. The cache was
removed (no gain for about 1000 added lines). Speed in `multi_siena` must come
from the MH steps (15.2, 15.4).

### 15.2 Tie lists (`src/network/TieList.h`)

`Network` and `DistanceTwoLayer` stored the ties of each actor in a
`std::map<int,int>`; now a sorted `std::vector<std::pair<int,int>>` with
the same interface (`find`, `lower_bound`, `insert`, `set`, `erase`).
`IncidentTieIterator` walks raw pointers. Changing a list invalidates its
own iterators (documented). Insertion is O(degree), but degrees are small
and iteration, which dominates, is contiguous.

### 15.3 Reusing contributions between ministeps (not done)

Idea: keep the contribution row of an ego and update only the effects that
a tie flip since its last ministep changed. `dev/verify/reuse_hitrate.R`
counts, on chains simulated with estimated parameters, how often a row would
still be valid when its ego is chosen again:

| data | ministeps that flip a tie | row still valid, ego-local effects | two-path effects |
|---|---|---|---|
| s50 (n = 50) | 90% | 6.1% | 2.6% |
| synthetic n = 300 | | 0.3% | 0.0% |

Between two ministeps of the same ego, nearly always a tie of the ego or
of a neighbour has changed, and alter effects (inPop, altX...) change a
column of every row with every flip. So rows would have to be patched
effect by effect almost always; the gain does not justify the code.
localML (14) uses the idea where it pays: there a tie flip changes the
probabilities of many other egos, which are updated, not recomputed.

### 15.4 NetworkCache

`NetworkCache::initialize(ego)` cleared its arrays of length n for every
ministep; now it remembers the entries it filled (`loutTouched`,
`linTouched`) and clears only those: O(degree) instead of O(n).

### 15.5 Verification and timing

All against a build of the same tree without 15.2 and 15.4 (with 14).

- `run_examples.R`, 10 models: all IDENTICAL. Times (serial, other jobs
  running, indicative):

  | model | before | after |
  |---|---|---|
  | ex4_continuous | 7.2 s | 5.9 s |
  | ex5_ML_missing | 4.1 s | 2.4 s |
  | x6_s50_beh | 12.5 s | 8.6 s |
  | x7_s50_ML | 162.9 s | 123.7 s |
  | x10_symmetric_B | 7.1 s | 6.3 s |

- `multi_baseline.R` / `multi_compare.R`: IDENTICAL (E2 fails in both
  builds, as before).
- `multi_siena`, serial, nmain 30, the models S and M of
  `final_benchmark.R` (6 groups of 25 / 50 actors): S 32.3 -> 27.8 s,
  M 382.6 -> 234.2 s (other jobs running, indicative), posterior means
  identical.
## 16. Inner loops after profiling (1.7.0)

Profiled with an in-process sampling profiler (1 ms, stack unwinding,
symbols from a `-g` build; ML s50, method of moments s50, multi_siena 6 x
25). Changes:

1. `FastMath.h`: `fastExp` rounds k with the 1.5 * 2^52 trick instead of
   `std::floor` (a library call with SSE2 only): 4.4 -> 2.7 ns.
   `fastExpShifted` (GCC/clang vector extensions, 2 doubles per operation)
   computes all exponentials of `calculateTieFlipProbabilities` (no
   settings) in one pass: 1.65 ns per value; the sum is still taken in the
   order of the alters. Values equal `fastExp` exactly; max error 1.4 ulp
   against `std::exp` (5 million arguments in [-720, 710]).
2. `Chain::lfirstMiniStepPerOption`: `std::unordered_map` with an inline
   hash (`OptionHash`, `OptionEqual`) instead of `std::map` with the
   out-of-line `operator<`; one lookup instead of two in `remove` and
   `updateSameOptionPointersOnInsert`. Only lookups, never ordered
   iteration.
3. `NetworkVariable::accumulateScores`: one reused buffer instead of three
   vectors per call; `DependentVariable::accumulateRateScores`: the
   `dynamic_cast` only with settings.
4. `fastLog` (Cephes log, 1 ulp; MinGW `log` uses x87 `fyl2x`): 12 -> 4.6
   ns. `MLSimulation.cpp` uses `fastLog` and `fastExp` throughout.
5. `EpochSimulation::chooseActor`: the running sums from
   `DependentVariable::rates()` without out-of-line `n()` and `rate(i)`
   per actor (same sums).
6. `Random.cpp`: the thread-local stream (MinGW emulated TLS, a
   `pthread_getspecific` per draw) is looked up only if some stream is
   installed (`gInstalledStreams`); serial runs skip it.

Check (`quick_check.R`: MoM s50 with transTrip, cycle3, inPop; ML the same;
network + behaviour s50 with avAlt; multi_siena 6 x 25, nmain 20): theta
and standard errors identical for MoM, ML and behaviour, multi_siena
posterior means within 1e-13. Time (single runs): MoM 1.1 -> 1.0 s, ML
39.0 -> 31.8 s, behaviour 1.5 -> 1.2 s, multi_siena 14.6 -> 12.3 s.
## 17. Message when the tie change probabilities fail (1.7.0)

`NetworkVariable::calculateTieFlipProbabilities` threw "total probability
non-positive (total = nan, actor, period)". Now
`probabilityFailureMessage` recomputes the contributions of the effects for
the permitted alters of that ego (its state is still set up) and names the
first effect with a parameter that is not finite, else the first effect
with a contribution that is not finite (with the alter), else the effect
with the largest |parameter x contribution|; plus the three largest
parameters of the variable and what to try. Kept under 1000 characters (R
truncates error messages at `warning.length`). Checked with transTrip at
`initialValue = Inf` (`thetaBound = Inf`).

`BehaviorVariable::calculateProbabilities` had no check: non-finite
probabilities passed into the choice unnoticed. Now a sum that is not
finite and positive throws `BehaviorVariable::probabilityFailureMessage`,
the same text for behaviour; it reads the contributions already stored per
effect (evaluation and endowment for a decrease, evaluation and creation
for an increase), so nothing is recomputed. Checked with linear at
`initialValue = Inf`; normal runs are unchanged (one comparison per
ministep).

## 18. Contributions per effect; fast paths by contribution class (1.7.0)

Profile (n = 300, `bench_large.R`, MoM): 28% of the time was in
`calculateTieFlipContributions`, mostly the store of each contribution into
`levaluationEffectContribution[alter][effect]` (a stride of one row per
alter for each effect), and 11% in `accumulateScores` reading it back; the
effects' own calculations were about 20% together.

**Kept: effect-major layout.** The three contribution arrays are now
`[effect][alter]` (one contiguous array per effect, allocated from the
effect counts of the model). `accumulateScores` first lists the permitted
alters (and those with and without an out-tie) in the order of the
iteration, then subtracts per effect, four effects at a time
(`subtractExpectations`): each score gets exactly the operations of the
former alter-outer loop, in the same order. `accumulateDerivatives` and the
change-contribution path index `[effect][alter]`. Results identical
(`quick_check`, `run_examples.R` + `compare.R`: all IDENTICAL, `bench_large`
identical theta and se); n = 300: 7.92 -> 7.11 s (-10.6%); n = 50 unchanged.

**Tried and removed: fast paths by contribution class.** The class of an
effect says for which alters its contribution need not be computed, with a
value taken from the effect's own `calculateContributions` for another
alter, so that results stay bit-identical: N1 (constant outside the alters
with a tie to or from ego), N2 (constant outside N1 and their neighbours),
ALTER (outside N1 a function of the alter's own ties in this network and of
constant data, kept per alter between ministeps with per-actor versions from
`Network::modificationCount` / `lastChangeSender`), CATEGORY (outside N1 a
function of the alter's value of covariate interaction1, given ego), DENSE.
Interactions take the class of their components.

- Classification of all effects by probe (`RSIENA_FASTPATH=probe`: all
  alters computed, recording which classes hold, bitwise, and in how many
  ministeps they were tested): `dev/fastpath/fastpath_probe.R` on s50 with a
  second network, behaviour with missing values, continuous, categorical
  (with missing) and changing covariates and a dense dyadic covariate, three
  data variants plus creation effects; `fastpath_classify.R` (at least 50
  tested ministeps; ALTER not for effects of behaviour or other networks).
  721 effect keys: 169 N1, 72 N2, 65 ALTER, 80 CATEGORY, 335 DENSE
  (`dev/fastpath/ContributionClassTable.h`, `probe_results.rds`).
- Check mode (`RSIENA_FASTPATH=check`: both, error on any bit difference):
  no difference for any effect on the probe data, `run_examples.R` and
  `bench_large.R` with the cov and tri effect sets; all results IDENTICAL.
- Speed: per effect, the first 64 calls alternated between the class path
  and all alters, timed, and kept the faster. Still n = 50: ML 31.7 -> 33.1
  s, `multi_siena` (n = 25) 12.3 -> 13.4 s (slower); n = 300: 1-3% faster
  (base 7.04 -> 6.91 s, cov 9.05 -> 8.83, tri 11.76 -> 11.59), after N2 was
  disabled (making N2, the ties of all neighbours, cost more than it saved).
  The class paths save the effects' own work, but after the layout change
  that is a few ns per alter; the fill, the partition and the bookkeeping
  per ministep cost about as much. Removed: about 900 lines for 1-3% at
  n = 300 and a loss at n = 50.
- Kept for later in `dev/fastpath/`: `contribution_classes.patch` (applies
  to this version; then copy `ContributionClassTable.h` to
  `src/model/variables/`), the probe and classification scripts and the
  results. Useful if the per-alter summation itself is restructured (e.g.
  summing the constant terms once, which is not bit-identical), or for
  expensive effects at large n.

Build note: R's make does not track header dependencies. After a change of
a class layout in a header, build with `--preclean`; a build without it
mixed old and new layouts and corrupted the heap (crash 0xC0000374).

## 19. R code of `multi_siena`: profile (1.7.0, nothing changed)

`Rprof` with line profiling; on Windows `Rprof` undercounts absolute time,
so only the shares are used.

- 6 groups of 50 actors (`dev/verify/multi_profile.R`, nmain 20): 98.2% of
  the samples are inside `.Call`, so the R code takes about 2%.
- 6 groups of 25 actors, random density and reciprocity, fixed egoX, nmain
  40 (`dev/verify/multi_profile_small.R`; split with
  `dev/verify/rprof_split.R`): 13.8% of the samples are outside `.Call`.
  Of all samples: `cycleIteration` 3.8 (`correctMatrix`, `eigen`,
  `chol2inv`, the `MHaccepts` bookkeeping with `tapply` / `Reduce`),
  `initializeBayes` 3.6 (once per run, so smaller with a larger nmain),
  `dmvnorm2` 2.3 (`mahalanobis`), `sampleVaryingParameters` 1.8,
  `bayesLoglik` 1.2, `sampleShift` 0.6, the rest below 0.2.
- The array writes with `<<-` into `zm` do not copy the arrays: their cost
  per iteration (1-5 us) does not grow with nmain.

Conclusion: the R code per iteration is about 2% (n = 50) to 10% (n = 25)
of the time, spread over many small functions. The most that rewriting
could give is 1-2% for small groups, for example a direct quadratic form in
`dmvnorm2` instead of `mahalanobis` (not bit-identical) and simpler
`MHaccepts` bookkeeping. Not done.

## 20. Link-time optimization: `install_lto()` (1.7.0)

The R installers for Windows (and usually macOS) are built without LTO:
`etc/x64/Makeconf` has `LTO_OPT =` empty, so `R CMD INSTALL --use-LTO` and
`UseLTO: yes` in `DESCRIPTION` do nothing. A user Makevars file with what
Makeconf does when `LTO_OPT` is set (`LTO = -flto=12`, `gcc-ar`, `gcc-nm`
and `gcc-ranlib`, and the compile flags added to `SHLIB_*LDFLAGS` so that
the link also optimizes) gives an LTO build of the package with the R
from CRAN; `-flto` is then on every compile line and on the link of
`RSiena.dll`.

Measured on Windows, gcc (Rtools45), mean of 2 runs each:

| Run | normal | LTO | |
|---|---|---|---|
| `quick_check` MoM, s50 | 0.95 s | 0.88 s | -8% |
| `quick_check` ML, s50 | 31.4 s | 28.7 s | -9% |
| `quick_check` behaviour | 1.20 s | 1.12 s | -7% |
| `quick_check` `multi_siena`, 6 x 25 | 12.1 s | 10.8 s | -11% |
| `bench_large` n = 300, base | 8.2 s | 7.7 s | -6% |
| `bench_large` n = 300, tri | 13.0 s | 12.2 s | -6% |

Results identical: theta and se of all `quick_check` and `bench_large`
runs, and `interpret_size`, `interpret_size_dynamics(useChangeContributions
= TRUE)`, the change contributions and the chains of a model with
`returnChains = TRUE, returnChangeContributions = TRUE`.

`install_lto(source, lib, jobs, repos, quiet)` (`R/install_lto.r`,
`man/install_lto.Rd`, `tests/install_lto.R`) does this for users:
`--use-LTO` if R was built with LTO, otherwise the settings in a temporary
file passed by `R_MAKEVARS_USER` (with the user's own Makevars copied in
first; nothing written to the home folder), `MAKEFLAGS=-j<jobs>`,
`--preclean`; on Windows it first unloads the DLL of the loaded RSiena,
which otherwise cannot be replaced. Tested on Windows from a session with
RSiena loaded (49 s with 12 jobs; estimates identical, same speed gain).
The Unix branch (adds `$(LTO)` to the compile flags; `-flto` for clang) is
not tested.

Source (`source = NULL`, the default): the version that is loaded, found
from its `DESCRIPTION` (`ltoSourceUrls`): `RemoteType: github` with
`RemoteSha` (remotes, pak, devtools) gives the GitHub archive of that
commit; a `Repository` field gives `src/contrib/` and
`src/contrib/Archive/RSiena/` of that repository (for `CRAN`: `repos` and
cloud.r-project.org), so a CRAN install gets the same version also after
CRAN has a newer one. Without either (installed from a local folder or
tarball) it stops and asks for the path. Before anything is compiled or
unloaded, `ltoCheckVersion` stops if the source (folder or tarball, read
from its `DESCRIPTION`) is older than the loaded version, unless
`force = TRUE`. Checked: a local install stops with the message; the
archive (1.4.7) and current CRAN (1.6.6) tarballs download; an older
tarball stops; a GitHub archive tarball (`stocnet/rsiena` main) installs
with `install.packages(..., repos = NULL)`; `install_lto(<clone>)` from a
loaded session installs with `-flto` (48 s).

The LTO link gives 11 warnings that the normal build does not give
("argument 1 value '18446744073709551615' exceeds maximum object size", at
`new T[n]` with an `int` n in `Network.cpp:161`, the dyadic covariates and
`DistanceTwoLayer.cpp:88`): gcc cannot prove n >= 0 across files. False
positives.
Not done: options 2, 4 and 5 of the list after section 19 (not storing
contributions without scores, vectorized exp, behaviour layout) were
already in the code (3.1, 16); option 3 (summing constant terms once)
needs the class paths of section 18.

## 21. PGO in `install_lto()`, AVX2 paths, LTO warnings, profiler (1.7.0)

**LTO warnings.** The 11 warnings of the LTO link ("exceeds maximum object
size", section 20) came from the overflow check of `new T[n]` for an `int`
n that gcc could not prove non-negative. `arrayCount(int)` (`Utils.h`)
throws for a negative count and returns `size_t`; used in `Network.cpp`
(`allocateArrays`), `DistanceTwoLayer.cpp` and the two dyadic covariates.
The LTO build now has no warnings.

**Profile-guided optimization, default of `install_lto()`.** The function
(now `ltoInstall()` with a wrapper) copies the source to a temporary folder
(the object files must have the same paths in both builds; a source folder
stays clean), builds it with `-fprofile-generate=<dir>
-fprofile-update=single` into a temporary library, runs `ltoTraining()` in
another R process (`Rscript --vanilla`), and installs with
`-fprofile-use=<dir> -fprofile-partial-training -fprofile-correction
-Wno-missing-profile`. `-fprofile-partial-training` keeps code that the
training does not run optimized as without PGO (not for size). Falls back
to LTO only if a step fails; gcc only (clang would need llvm-profdata).
Always through the temporary Makevars now (no `--use-LTO` branch: the
flags of PGO must be added anyway). A notice in color (RStudio and
terminals; not Rgui, not with `NO_COLOR`) says that the training takes
extra time.

Training: s50 with a covariate (transTrip, transRecTrip, outAct, inPop,
egoX, altX, simX): MoM (nsub 2, n3 100), ML (nsub 1, n3 20), `multi_siena`
(4 groups of 25, nmain 6); other effects and seeds than the timings. With
`-fprofile-update=atomic` the training took 326 s (ML 278 s); with `single`
55 s, and 30 s after shortening ML (n3 50 -> 20) with the same gain. Total
`install_lto()` on this machine (23 jobs): 150 s.

Behaviour and two networks: not in the training, and not needed. With the
network-only training, behaviour (`quick_check` Beh) was 7% faster than LTO
alone and a model with two networks (friendship and a perturbed transposed
copy, crprod both ways, `multiplex_bench.R` in the scratchpad) 8%.

| Run (mean of 2) | LTO | LTO + PGO |
|---|---|---|
| `quick_check` MoM | 0.87 s | 0.81 s (-7%) |
| ML | 28.9 s | 25.8 s (-11%) |
| behaviour | 1.10 s | 1.02 s (-7%) |
| `multi_siena` | 10.6 s | 9.5 s (-10%) |
| two networks | 6.20 s | 5.71 s (-8%) |
| `bench_large` base / tri | 7.60 / 12.03 s | 7.46 / 11.96 s (-1%) |

All estimates identical (theta and se of every run).

**AVX2 paths (`FastMath.h`).** `fastExpShiftedAvx2` (four doubles per
operation, the operations of `fastExp` per element) and
`addSignedTermsAvx2` (`sums[k] += parameter * (signs[k] * values[k])`, the
evaluation logits in `calculateTieFlipContributions` when contributions are
not stored), with `__attribute__((target("avx2")))`, chosen at run time by
`haveAvx2()` (`__builtin_cpu_supports("avx2")`, which also checks the
operating system; `RSIENA_NO_AVX2` turns it off). No FMA, so the values are
identical. On x86 with gcc or clang only (`SIENA_AVX2_DISPATCH`); normal
builds get it too, not only `install_lto()`. Checked in the disassembly that
the one aligned 32-byte stack store uses a pointer aligned by the function
itself (`and $-32`), as the Windows x64 stack is only 16-byte aligned.

| LTO build, mean of 3 | AVX2 off | AVX2 on |
|---|---|---|
| MoM | 0.877 s | 0.847 s (-3%) |
| ML | 27.74 s | 25.94 s (-6.5%) |
| behaviour | 1.113 s | 1.097 s |
| `multi_siena` | 10.65 s | 10.48 s (-1.5%) |
| `bench_large` base | 7.94 s | 7.61 s (-4%) |

Identical with AVX2 on and off and to the LTO build without the paths.

All together, `install_lto()` (LTO + PGO + AVX2) against LTO alone: MoM
0.86 -> 0.78 s, ML 28.2 -> 23.8, behaviour 1.10 -> 0.97, `multi_siena`
10.6 -> 9.07, two networks 6.16 -> 5.32, n = 300 about -3%; against the
normal build of section 18 (`lib_fp`): MoM -18%, ML -24%, behaviour -19%,
`multi_siena` -25%, n = 300 -6 to -8%. All identical.

**Profiler (`dev/profile`).** `sampler.cpp` (1 ms stack samples of the R
thread), `build.R` (sampler and the `install_lto()` build with `-g` and no
`-s`: `ltoInstall(extraFlags = "-g", extraMakevars = "DLLFLAGS =
-static-libgcc")`), `profile.R` (workloads MoM, ML, multi, beh, large) and
`analyze.R` (with the symbol table for the functions that `addr2line` does
not name with LTO: before, 37% of the ML samples were "??"). See
`dev/profile/README.md`.

Profile of that build, self time (% of samples):

| | ML | `multi_siena` | MoM | n = 300 |
|---|---|---|---|---|
| `calculateTieFlipContributions` | 10.5 | 7.2 | 17.5 | 25.0 |
| `calculateTieFlipProbabilities` | 7.3 | 4.8 | 5.8 | 3.9 |
| `fastExpShiftedAvx2` | 7.1 | 5.8 | 4.6 | 1.9 |
| `addSignedTermsAvx2` | 5.4 | 3.5 | | |
| `Network::tieValue` | 7.5 | 7.2 | 2.5 | |
| `Network::changeTieValue` | 6.0 | 7.9 | 1.3 | |
| `calculatePermissibleChanges` | 4.7 | 4.0 | 3.9 | 1.7 |
| `TwoPathTable` (calculate, performFirstStep) | 9.0 | 4.8 | 6.1 | 4.8 |
| `fastLog` | 4.0 | 3.3 | | |
| `__dynamic_cast` | 1.8 | 2.9 | 1.8 | |
| `accumulateScores` + `subtractExpectations` | | | 10.8 | 10.1 |
| effects' `calculateContributions` (in the top 22) | 14 | 6 | 11 | 22 |
| R (`[R.dll]`) | 1.8 | 13.4 | 12.3 | 12.8 |

Candidates: `tieValue` / `changeTieValue` in ML and `multi_siena` (13 to
15%: the sorted tie vectors, searched per ministep in `setStateBefore` and
`makeChange`), `__dynamic_cast` (2 to 3%, `dynamic_cast` per ministep, e.g.
`NetworkVariable::probability`), `TwoPathTable` (5 to 9%).

## 22. Tie lookups (tried, removed); RSiena 1.6.14 against 1.7.0

**Branch-free tie lookups (tried, removed).** The profile of section 21 shows
`Network::tieValue` and `changeTieValue` at 13 to 15% in ML and
`multi_siena`. Their callers (`analyze.R` with a function name) are the ML
moves along the chain (`setStateBefore`, already incremental (3.7),
`executeMiniSteps`, `move`) and `onTieIntroduction` / `onTieWithdrawal`; the
time is in the binary searches of `TieList::lower_bound`. Tried: for lists
of at most 32 ties, the position as the count of neighbors < key, without
branches. Identical results; LTO builds, mean of 3 (`lib_avx` against
`lib_tl`): MoM -2.0%, ML -0.9%, behaviour +0.3%, `multi_siena` -0.4%, two
networks -0.6%, n = 300 +2.5%. Not worth it; `TieList.h` is unchanged. The
number of tie changes is what the chain needs, and a change costs two
binary searches over a few ties.

**RSiena 1.6.14 against 1.7.0** (`dev/verify/compare_1614.R`, default
algorithm unless given; n = 300: `bench_large.R`, n3 200, base and tri
effect sets). 1.6.14: `dev/verify/lib_multi_ref` with multiSiena 1.2.40
(`lib_multi_baseline`) for `multi_siena`; 1.7.0: the normal build (as from
CRAN; with the AVX2 paths) and the build of `install_lto()` (LTO, PGO,
AVX2). Both 1.7.0 builds contained the branch-free lookups above (at most
2% either way). Mains power, performance mode (on battery with the
"Silent" plan everything ran 3 to 4 times slower); mean of 2 rounds,
interleaved.

| Model | 1.6.14 | 1.7.0 | 1.7.0 `install_lto()` |
|---|---|---|---|
| MoM, s50, transTrip, cycle3, inPop | 6.55 s | 1.98 s (3.3x) | 1.70 s (3.9x) |
| network and behaviour | 14.88 s | 4.39 s (3.4x) | 3.78 s (3.9x) |
| two networks | 36.92 s | 13.00 s (2.8x) | 10.96 s (3.4x) |
| ML (nsub 2, n3 200) | 138.5 s | 33.0 s (4.2x) | 26.9 s (5.1x) |
| MoM, 4 processes (1.6.14: PSOCK cluster; 1.7.0: threads) | 2.49 s | 0.91 s (2.7x) | 0.81 s (3.1x) |
| `multi_siena`, 6 groups of 25, nmain 100 | 207.7 s | 51.1 s (4.1x) | 39.8 s (5.2x) |
| MoM, n = 300, base | 48.6 s | 6.54 s (7.4x) | 6.04 s (8.0x) |
| MoM, n = 300, tri | 136.0 s | 11.07 s (12.3x) | 10.17 s (13.4x) |

Estimates: MoM, behaviour, two networks and ML agree with 1.6.14 to the
printed digits (largest difference 0.00 standard errors; 4 processes 0.10,
another random stream); the two 1.7.0 builds are identical to each other in
every model. `multi_siena`: the chains diverge from the first steps
(`fastExp`, 9.5) and nmain 100 is too short to compare them; the agreement
of the posteriors with multiSiena is checked in 9.5 and 10.2.

**`make` hung in `install_lto()` (9 December 2026).** Run from RStudio,
step 1 (the build for the training) compiled 166 of the 326 object files in
13 seconds and then stopped: `make` had no child processes and used no CPU,
for 30 minutes. It stopped at the same file with 23 and with 8 jobs. The
same build in `Rscript`, also with R's console on pipes, took 55 seconds.
Cause: step 1 used `install.packages(quiet = TRUE)`; in RStudio's R on
Windows the hidden output went to a pipe that was not read, and by file 166
the build had written about 64 KB, the size of a Windows pipe buffer, so
`make` blocked on its next write. Now `ltoBuild()` runs `R CMD INSTALL`
with `system2(stdout = log, stderr = log)`: the output goes to log files in
a temporary folder, which `install_lto()` prints, and the end of the log is
printed if a build fails. The default number of jobs is now at most 8 (more
gains little, most of the time is in the link).

## 23. Dense tie matrix and `static_cast` per ministep (10 December 2026)

From the review (tie lookups and `dynamic_cast`, the candidates of section 21). `Network` keeps the tie values of networks with
at most 262,144 cells also in an `int` matrix (`lpDense`), written in
`changeTieValue` and, through the tie lists, in the copy constructor,
`operator=` (cells of the old ties set to 0, then those of the new ones:
O(ties), as the list copy, since ML assigns the observed network in every
step) and `clear`; `tieValue` is inline and reads the matrix.
`changeTieValue` still searches the list, which it must keep sorted. The
`dynamic_cast` calls per ministep (`NetworkVariable::probability`,
`missing`, `structural`, `validMiniStep`, `NetworkChange::makeChange`,
`BehaviorChange`, `Chain`, `MLSimulation`) are `static_cast` where the type
is guaranteed (the ministep of a network variable, or after
`networkMiniStep()`), and `networkVariable()` / `behaviorVariable()` plus
`static_cast` where the cast was a type test.

A scratch script (`siena07` with fixed seed per library): s50, three waves, seed 1, normal build;
`lib_before` (outAct.c fix only), `lib_nodense` (`static_cast`, matrix
threshold 0) and `lib_jobs` (both), interleaved, two rounds:

| Model | before | `static_cast` | both |
|---|---|---|---|
| MoM, network and behavior, n3 500 | 3.6, 3.7 s | 3.9, 3.7 s | 3.5, 3.3 s |
| ML, transTrip, nsub 2, n3 200 | 146.2, 145.1 s | 144.7, 144.4 s | 137.8, 137.3 s |
| ML, network and behavior | 231.2, 229.1 s | 227.0, 227.9 s | 216.1, 217.0 s |

Estimates identical to all printed digits in every run.

## 24. Rate effects against 1.6.14; nwarm and nmain (1.7.0)

**Rate effects.** The warning fixes changed the code of the diffusion rate
scores (section 23), so the rate effects were compared with 1.6.14
(`dev/verify/lib_multi_ref`), method of moments, s50 with smoking as
covariate. Network: RateX, outRate, inRate (and outRateLog alone);
behavior: RateX, outRate, avExposure, with avAlt. Targets identical;
simulated statistics at fixed parameters (`simOnly`, n3 2000 and 200, seed
123) identical to all printed digits, means and standard deviations; the
derivative matrix from the scores (nsub 0, `findiff = FALSE`) identical;
full estimates identical for RateX, outRate and outRateLog.

The full estimation of the avExposure model differs after phase 2 (first
rate 5.822 in 1.6.14, 5.749 now, seed 123). Not from this work: the
library before it gives the same as now. A bisection over the commits since
1.6.14 (each built in its own worktree) gives Step 6, `31ad2cd` (`fastExp`,
section 9.5): the last bit of an exponential differs, a random choice in a
long phase 2 then differs, and the chain goes another way. This model
converges loosely (tconv.max 0.11 to 0.31); over seeds 1 to 5 the estimates
of both versions overlap (first rate 5.83 to 5.86 now, 5.78 to 5.87 in
1.6.14; avExposure 0.37 to 0.49 now, 0.36 to 0.49 in 1.6.14). So no
error. `tests/rate_effects.R` checks targets, fixed-parameter statistics
and derivatives against stored 1.6.14 values, with tolerances for other
platforms.

**nwarm and nmain.** The help page asked for `nwarm >= 5` and
`nmain >= 10`, the code enforced nothing (the old `<<-` lines did not
work, see NEWS). Now `nmain >= 5` (as the manual) and `nwarm >= 0`, checked
in `set_algorithm_mcmc()` and in `multi_siena()`. `nwarm > 0` is not
needed: the warming only updates the proposal covariance matrices from the
draws of its first half, and with `prevBayes` it was already 0. The loop was
`1:nwarm`, which for 0 ran `ii = 1, 0`; now `seq_len(nwarm)`. With nmain 5
the three parts of the main phase have 1, 3 and 1 iterations; below 3 a part
would run backwards.

**Keeping the tables of an ego (tried, removed).** `NetworkCache::initialize`
returned at once when the ego and the modification count of the network were
those of the previous call (all changes of a network increase the count), so
the tie indicators and configuration tables were kept. Identical results.
One run each on n = 300 (`bench_large.R` MoM; ML on its network with
transTrip, cycle3, inPop, outAct, egoX, altX, simX, `n3 = 20`): MoM 9.85 and
7.45 s before, 6.83 and 8.77 s after (noise); ML 244 -> 236 s. Extended to
s50 ML, two rounds: transTrip 31.4 / 28.7 s before, 32.8 / 29.8 s after;
network and behavior 46.5 / 44.9 s before, 51.5 / 46.8 s after. Slower in
all four, so removed: the same ego with an unchanged network is rare
(section 15.3), and the check costs more than it saves.

## 25. Speed of the current build: normal against `install_lto()`

Current source (sections 23 and 24 included), built normally (as from CRAN,
with the AVX2 paths) and with `install_lto()` (LTO, PGO, AVX2; 155 s with 12
jobs). Models of section 22 (`dev/verify/compare_1614.R`; n = 300:
`bench_large.R`, n3 200, base and tri). Mains power, turbo on; mean of 2
rounds, interleaved. The 1.6.14 column is copied from section 22 (not run
again; another day, so the ratios to it are approximate).

| Model | 1.6.14 (sec. 22) | normal | `install_lto()` | LTO gain |
|---|---|---|---|---|
| MoM, s50, transTrip, cycle3, inPop | 6.55 s | 1.94 s (3.4x) | 1.69 s (3.9x) | -13% |
| network and behaviour | 14.88 s | 5.13 s (2.9x) | 4.05 s (3.7x) | -21% |
| two networks | 36.92 s | 14.72 s (2.5x) | 11.74 s (3.1x) | -20% |
| ML (nsub 2, n3 200) | 138.5 s | 36.45 s (3.8x) | 29.90 s (4.6x) | -18% |
| MoM, 4 processes | 2.49 s | 0.91 s (2.8x) | 0.87 s (2.9x) | -4% |
| `multi_siena`, 6 groups of 25, nmain 100 | 207.7 s | 53.5 s (3.9x) | 45.8 s (4.5x) | -15% |
| MoM, n = 300, base | 48.6 s | 7.31 s (6.6x) | 7.00 s (6.9x) | -4% |
| MoM, n = 300, tri | 136.0 s | 12.35 s (11.0x) | 11.92 s (11.4x) | -3% |

Estimates of the two builds identical in every model (theta and se; for
`multi_siena` the posterior means). The variation between the two rounds
was up to 15% (`multi_siena` normal 49.8 and 57.3 s, two networks LTO 10.7
and 12.8 s), so differences of a few percent are not significant. The normal
build was slower here than in section 22 for behaviour and two networks
(4.39 and 13.00 s there), with the same estimates; the changes since then
made ML faster on s50 (section 23), so most likely the state of the machine.
