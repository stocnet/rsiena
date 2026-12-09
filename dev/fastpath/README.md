# Fast paths by contribution class: tried, identical results, not worth it

Summary: do not implement this again expecting a large gain. Full details
are in `dev/CHANGES_robert.md`, section 18 (RSiena 1.7.1, December 2026).

## The idea

Most network effects do not need to be computed for every alter. Outside a
small set of alters near ego, the contribution of an effect is either
constant or depends only on the alter. The fast path computes the
contribution only for the alters where it can differ, and copies the value
of a computed alter to the others. Because the copied value comes from the
effect's own `calculateContributions`, the results stay bit-identical.

There are five classes:

| Class | Meaning | Examples |
|---|---|---|
| N1 | constant over the alters with no tie to or from ego | density, recip, outAct, inAct, egoX, isolateNet |
| N2 | constant outside N1 and the neighbours of N1 | transTrip, transRecTrip, cycle3, gwespFF, between |
| ALTER | outside N1, a function of the alter's own ties and of constant data; kept per alter between ministeps | inPop, outPop, altX (covariate), altDist2 (covariate) |
| CATEGORY | outside N1, a function of the alter's value of covariate interaction1 | simX, sameX, egoXaltX, altX (behaviour) |
| DENSE | every alter is computed | balance, X (dyadic), effects of other networks |

## What was done

- `RSIENA_FASTPATH=probe` computed every alter and recorded which classes
  held, bit for bit, for every network effect (`fastpath_probe.R`). The data
  were s50 with a second network, behaviour with missing values,
  continuous, categorical, changing and dyadic covariates, in three data
  variants, plus the creation effects.
- `fastpath_classify.R` turned the probe results into the class table
  (`ContributionClassTable.h`; the raw results are in `probe_results.rds`).
  There were 721 effect variants: 169 N1, 72 N2, 65 ALTER, 80 CATEGORY and
  335 DENSE.
- `RSIENA_FASTPATH=check` computed both ways and stopped at any difference.
  It found none on the probe data, on `run_examples.R`, or on
  `bench_large.R` with the cov and tri effect sets. All results were
  identical to the code without fast paths.

## Measured speed

For each effect, the first 64 calls were timed both ways and the faster
way was kept.

| Model | Fast paths off | Fast paths on |
|---|---|---|
| ML, s50 (`quick_check.R`) | 31.7 s | 33.1 s |
| `multi_siena`, 6 groups of 25 actors | 12.3 s | 13.4 s |
| MoM, n = 300 (`bench_large.R`), base effects | 7.04 s | 6.91 s |
| MoM, n = 300, cov effect set | 9.05 s | 8.83 s |
| MoM, n = 300, tri effect set | 11.76 s | 11.59 s |

The n = 300 results are with N2 turned off. Building N2 visits the ties of
all of ego's neighbours, and that cost more than the class saved.

## Why it does not help

1. The fast path saves only the effects' own work per alter. With batched
   effects that work is a few nanoseconds per alter. Copying the values,
   partitioning the alters and the bookkeeping per ministep cost about as
   much.
2. Identical results need the same sum per alter: each logit is still
   0 + p1 c1 + p2 c2 + ... over all effects, and all contributions must
   still be stored for the scores.
3. The time went into memory access. Storing the contributions per effect
   instead of per alter gave 10% at n = 300 and was kept.

## When it could be worth trying again

- Effects that are expensive per alter in very large networks (several
  thousand actors).
- If the summation is restructured, for example by summing the constant
  terms once for all alters. That is not bit-identical, but agrees to about
  1e-15.

## How to apply the patch

`git apply dev/fastpath/contribution_classes.patch` (made against 1.7.1),
then copy `ContributionClassTable.h` to `src/model/variables/`, and build
with `R CMD INSTALL --preclean .` (the patch changes headers). The patch
contains the probe and check modes and the timing-based choice.
