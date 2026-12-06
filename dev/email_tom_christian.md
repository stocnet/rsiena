Subject: RSiena: speed-ups, threads, multi_siena in RSiena, and a list of possible bugs

Dear Tom and Christian,

I have been working on a branch of RSiena (`robert`, based on 1.6.14) on
speed, parallel computing and some bugs, and I would like to give you an
overview before I suggest merging any of it. `dev/STATE_robert.md` is a
short overview of what is different from 1.6.14. `dev/CHANGES_robert.md`
describes every change, grouped by area, with the reasons, line numbers,
effect on results and how it was checked. The scripts used for checking
are in `dev/verify/`.

1. Speed, with identical results

By default (no `nbrNodes`), `siena()` / `siena07()` give exactly the same
results as 1.6.14, with the same random numbers, only faster. On s50, `siena07()`
is about 2.2 times as fast for a network, 2.7 times for network + behaviour,
and 2.5 times for ML. On a larger network (300 actors) it is 5.5 to 8.8
times as fast, more so with more effects. These gains come from changes in the C++ code: the
frequently used effect calculations, covariate access, the ML probability of
a ministep, and fewer copies of networks and data. I checked each change
for bit-identical results on a set of reference runs and on all effects.
The one exception is the continuous behaviour model, which differs in the
last bits (at most 7e-12).

2. Threads with nbrNodes

With `nbrNodes = k >= 2` the work now runs in k threads within the R
process, instead of a PSOCK cluster. There are no new options or arguments.
Without `nbrNodes`, nothing runs in parallel.
- Method of moments: the simulations of each step run in threads, with one
  random stream per simulated period, so the results are reproducible for a
  given seed and k. Phase 2 scales its gain and subphase lengths with k;
  the old rule did not converge for larger k.
- ML: the periods run in threads, and phase 3 runs k independent chains.
  With more nodes than periods, the extra nodes run extra chains of the
  periods in phases 1 and 2, and their results are averaged per period. When
  every period has at least two chains, phase 2 is shortened as for the
  method of moments.
- Every option works in the threads: finite differences, `returnChains`,
  change contributions, the chain store, `lrt` and `phase2imp` with their
  likelihoods of stored chains, and `storeScores` in `multi_siena`.
- Compared with the original at the same number of cores (its PSOCK
  cluster), on s50 with k = 4 the method of moments is 2.9 to 3.3 times as
  fast. That is despite twice as many phase 2 simulations, which the new
  rule needs for convergence. ML with k = 2 is 2.7 times as fast. (The
  original allows at most k = 2 for ML here, one process per period.)
  Results agree within Monte Carlo error.
A cluster passed in `cl` still works as before.

3. Bayesian estimation (multiSiena) inside RSiena

I have included `multi_siena` (multiSiena 1.2.40) in RSiena itself. Without
other changes it gives identical results to multiSiena 1.2.40. On top of
that:
- Speed: the chain steps and log likelihoods of all groups and periods run
  in one call, log likelihoods are reused, and `nbrNodes` runs them in
  threads (before, `nbrNodes >= 2` stopped with an error). `prevBayes`
  works; before, it also stopped with an error.
- Optional adaptive direction sampling (`adsChains = K`): K chains that
  propose moves along the differences between them.
- A revised sampler: scale factors are adapted during warming (instead of
  `improveMH`), the proposal covariances come from the warming draws, the
  rates are proposed on the log scale, and there is a joint shift of mu and
  all groupwise parameters. This changes the results within MCMC error, not
  exactly.
- Groups may now have different numbers of periods. The rates of the periods
  a group does not have are latent parameters without likelihood, so they
  do not affect the posterior of the other parameters.
- In a benchmark against multiSiena 1.2.40 (25-actor groups, 3 seeds), the
  serial run is about 2.1 times as fast, with the same single core. With 4
  threads it is 5.4 times as fast as the original, which could only run
  serially (its `nbrNodes` failed). The effective sample size per minute is
  5 times as high serially for the slowest parameter, and 17 to 26 times
  with 4 threads. R-hat improved
  from 1.12 to 1.02-1.05, and the posterior means agree with the original
  within Monte Carlo error.

All timings were measured on one laptop (Intel i7-14650HX) with the CPU
at full speed, which I monitored during the runs, the two versions
alternating; section 1.4 of the overview describes the conditions.

4. Bugs

I fixed a number of crashes and errors that do not affect results where the
code worked (ML with `lrt = TRUE` always stopped at the end of phase 3;
several in multiSiena: `nbrNodes`, `prevBayes`, `summary` with
`priorSigEta`, `multi_glue`), and two effect bugs (avDeg; non-integer
covariates in the sameXTransTrip family). In multi_siena I also fixed some
issues that do change results:
- the chains were simulated with the parameters of the start of a cycle
  instead of the current ones;
- mu and Sigma were computed from rates of mixed groups and periods when
  groups have more than one period;
- in print and summary, and in the starting values, rates were paired with
  the wrong variable and period when there are several dependent variables
  and periods.

Many other possible bugs I did not change, because fixing them would change
results. They are listed in section 7 of the overview and section 12 of
the change log, and
`dev/verify/bugs_repro.R` reproduces them with the unchanged RSiena 1.6.14.
Examples are the change contributions of totSim / totSimPopAlt, avAltPop /
totAltPop for down steps, the avXAltDist2 family and quad_cc, and the
settings model, which cannot be specified. I would very much like your
view on which of these are real bugs and which are intended.

5. Smaller things

- `returnDeps` also accepts a number k, to keep only k evenly spaced phase 3
  simulations.
- C++ errors are now handled safely, and a memory leak and an endless loop
  in model type B were fixed.
- The `byGroup` / `onlyLoglik` branches of `maxlikec` (used only by the old
  multiSiena MCMC code) are removed.

I would be glad to go through any of this with you, and to split it into
smaller pull requests in whatever order is most convenient for you.

Best wishes,
Robert
