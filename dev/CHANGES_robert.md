# Change log: `robert` branch (streamlining / performance / bug fixes)

Base commit: `2c36ea4` (RSiena 1.6.14, "Merge pull request #155").
Line numbers are those of the **new** file unless marked "old".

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
