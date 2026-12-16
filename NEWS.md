# RSiena 1.7.0 (2026-12-13)

Branch `robert`; details in `dev/STATE_robert.md` and `dev/CHANGES_robert.md`.

## Effects

  * New effects for the diversity D_i of a covariate V among the alters of
    i (number of distinct values, or variance): network effects `egoDivX`,
    `egoVarX` (D_i), `altDivX`, `altVarX` (sum of D_j of the alters),
    `sameXVar` (ties to alters with the same number of distinct values),
    `varXDiff`, `varXAbsDiff` (difference and absolute difference of D_i
    and D_j; `parameter` 1 distinct values, 2 variance); behavior effects
    `divXAlt`, `varXAlt` (z_i D_i). The network effects can also be used
    for endowment and creation (statistic: the sum of the change statistics
    over the ties lost or gained). Test `tests/diversity_effects.R`.
  * New network effects of Burt's constraint, with the same `parameter`
    versions as the behavior effect: `constraint` (ego's constraint),
    `constraint_alter` (sum of the constraint of the alters; the change
    statistic includes the change of the alters' constraint by the tie)
    and `constraint_alter0` (sum of the constraint of each alter without
    the tie to it; change statistic as for a covariate), and
    `constraintDens`, `constraintHier`: the second and third term of
    constraint (Everett and Borgatti 2020; Burt's C-density and
    C-hierarchy). Actors without contacts have constraint 0. All five can
    also be used for endowment and creation (statistic: the sum of the
    change statistics over the ties lost or gained). They need the
    ties among the contacts, so they are slower than most effects. Test
    `tests/constraint_network.R` (also against the paper's Fig. 1).
  * New behavior effect `constraint`: z_i (c_i - cbar), with c_i Burt's
    constraint of ego in the network (0 for actors without contacts), cbar
    the mean over all actors in the observed networks;
    `parameter` 1 (all ties symmetrized), 2 (ego's out-ties,
    symmetrized ties of the alters) or 3 (fully directed). Test
    `tests/constraint_behavior.R`.
  * New effect `transMedTripX` (directed networks, covariate or behavior
    V): transitive mediated triplets h -> i, h -> j, i -> j weighted by
    V of the mediator h, the actor tied to both i and j; the analogue of
    `transTripX` for `transMedTrip`. Effects objects of directed networks
    with covariates or behavior get this row, so the numbers of the
    effects after it change.
  * `WXX` for a two-mode network is now also offered for a changing dyadic
    covariate on its first node set (it was only offered for a constant
    one). Effects objects of such data get these rows, so the numbers of
    the effects after them change.

## Effects (branch `lessLocal-pr`, merged)
  * New `activity alter` effect, with a non-centered variant
    (`ActivityAlterEffect.cpp`).
  * New non-centered variant of the `popularity alter` effect
    (`PopularityAlterEffect.cpp`).
  * New alter-wise geometrically weighted version of the distance-2
    family behavior effects, available in non-centered form only
    (`TotalGwInAltDist2NCEffect.cpp`).
  * New `totGwdspFF`/`totGwdspFB` effects (`TotalGwdspEffect.cpp`,
    plus `_nc` non-centered variants), the network-only controls for
    the existing `totGwdspFFAlt`/`totGwdspFBAlt` effects: they depend
    on ego's (geometrically weighted) count of two-paths/two-stars
    only, not on the alters' behavior values.
  * New covariate `gwdspFFX`/`gwdspFBX` effects (+ `_nc` variants,
    `CovariateGwdspEffect.cpp`), the geometrically weighted
    dyadwise-shared-partner kernel on the network side: for each
    distance-2 alter, its covariate value is weighted by the GW count
    of shared partners linking it to ego. Used as a building block for
    weighted indirect homophily (e.g. in interaction with `egoX`).
  * New covariate `gwdist2XFF_nc`/`gwdist2XFB_nc` effects
    (`GwCovariateAlterFunction.cpp`/`GwCovariateInAlterFunction.cpp`):
    unlike the `gwdspX` kernel above, the geometric weighting here
    applies to the distance-2 neighborhood reached through a single
    intermediary, modeling exposure saturation through one gateway
    rather than damping redundant paths to the same alter. Only
    available non-centered.
  * New `gwdspFFExposure`/`gwdspFBExposure` and
    `gwdist2FFExposure`/`gwdist2FBExposure` diffusion-rate effects
    (`GwDist2ExposureEffect.cpp`, `GwdspExposureEffect.cpp`), the
    geometrically weighted counterparts of `totInExposureDist2`/
    `anyInExposureDist2`.
  * Group-level effects (`AverageGroupEffect`,
    `DegreeWeightedAverageGroupEffect`) corrected and expanded.
  * Added non-centered (`_nc`) variants of the `altX`, `egoX`,
    `egoXaltX` covariate effects and the `totInDist2`/`gwInAltDist2`
    distance-2 effects, as lower-order controls; covariate effects now
    more consistently respect non-centering even when the covariate
    itself is centered by the user.
  * `AverageAlterInDist2NCEffect`/`TotalGwdspAlterNCEffect` (separate
    non-centered classes) replaced by an `nc` constructor flag on
    `AverageAlterInDist2Effect`/`TotalGwdspAlterEffect`; fixed a bug in
    `QuadraticShapeNCEffect` (not previously reachable/live).
  * Removed unused/superseded effect classes `AverageTwoInStarAlterEffect`,
    `DoubleMixedStarEffect`, `StarMixedStarEffect` and the generic
    helpers `MixedOnlyTwoPathFunction`, `SameCovariateInTiesFunction2`.
  * Cleanup of other diffusion rate effects.
  * `totDist2_nc` no longer crashes R: `EffectFactory` took its network and
    covariate names as for the two-network effect `totDist2W`.

## Functionality

  * `interpret_size(..., getChangeStats=TRUE)`: the change statistics and
    toggle probabilities are given also for the last observation (with the
    observed values there and the covariates of the last period); the
    other components are still for the starts of the periods.
    `RSiena:::getChangeContributions()` has the argument `lastObservation`.
  * `multi_siena`: `set_algorithm_mcmc(initialEstimation=)` chooses the
    starting values. `"global"` (the default) as before; `"groups"`:
    `siena()` for each group separately, the non-varying parameters start
    at the mean, the varying ones of each group at its own estimate, `mu`
    and `Sigma` at their mean and covariance matrix between the groups;
    group-level effects (constant within groups) start at the regression
    of the groupwise density (linear shape) estimates on them. The means
    and standard deviations between the groups are reported, and the
    estimates and standard errors are in `groupEstimates` of the result.
    `prevAns` can be a list of `siena()` results, one for each group,
    instead of estimating them. `"none"`: no method of moments estimation,
    a purely Bayesian estimation from the initial values of the effects.
  * `multi_siena(priorSigmaFromPrewarm=TRUE)`: the prior scale matrix
    `priorSigma` from the covariance matrix between the groups of the
    varying parameters in the pre-warming phase.
  * Faster simulation (C++): about 2.2 to 2.7 times as fast for the method
    of moments and ML on s50, 5.5 to 8.8 times on a network of 300 actors;
    results identical to 1.6.14 without `nbrNodes`.
  * `nbrNodes >= 2` runs threads within the R process instead of a PSOCK
    cluster, for the method of moments, ML and `multi_siena`; phase 2 scales
    gain and subphase lengths with `nbrNodes`. ML with more nodes than
    periods runs extra chains per period.
  * `multi_siena` (multiSiena 1.2.40) is part of RSiena, faster, with
    `nbrNodes`, optional adaptive direction sampling (`adsChains`), a revised
    sampler and groups with different numbers of periods.
  * New function `get_priors()`: the prior arguments of `multi_siena`, with
    the right dimensions, named after the effects, with default values.

  * `multi_siena()` estimates one group: `data` may be a siena data object
    (from `make_data_rsiena()`). All estimated parameters then have the
    normal prior with mean `priorMu` and covariance matrix `priorSigma`
    (the basic rates: centered at their initial method of moments
    estimates, variance 4 times their squared standard errors); there are
    no global mean parameters or between-group variances. `print()`,
    `summary()`, `shortBayesResults()`, `extract_posteriorMeans()`,
    `siena_table()` and `get_priors()` give the results and priors of the
    group; `plotPostMeansMDS()` stops (it needs two or more groups).
    Before, `multi_siena()` stopped for one group.
  * New function `install_lto()`: installs the RSiena that is loaded again
    from source, with link-time optimization and (by default) profile-guided
    optimization, trained on a few short estimations. Estimation is then
    about 15 to 20% faster for 50 actors and 5% for 300 actors, with the
    same results. The training takes one more build and about half a
    minute; `pgo = FALSE` skips it. It compiles with at most 8 jobs by
    default, and writes the compiler output to log files (in RStudio on
    Windows, hidden output had filled a pipe and stopped the build). By
    default it downloads the source of
    the installed version (the same GitHub commit, or the same version from
    CRAN or its archive); a tarball or a clone of the repository can be
    given instead. It does not install an older version than the loaded
    one unless `force = TRUE`. It works without an R that was built with
    LTO, through a temporary Makevars file.
  * The siena07 window (`batch = FALSE`) has a column with the effects:
    dependent variable, `shortName`, and `interaction1` and
    `interaction2` where given (rate parameters with their period;
    interactions with the effects they combine, e.g. `egoX alc x
    transTrip`). All
    parameters are shown, not only the first 30; one scrollbar (or the
    mouse wheel) scrolls the effects and the three value columns together.

  * `localML = TRUE` also accepts alter-local effects (inPop, outPop,
    reciPop, the assortativity effects, gwdspFF/FB, cycle4, distance-2
    effects and others) for one directed network: for egos away from the
    toggled tie only the logits of its two actors are updated. More effects
    are marked local in `allEffects` (covariate ego/alter/similarity
    effects, gwesp, threshold and degree-difference effects and others).
    Interactions are as local as their least local part.
  * `siena()` and `siena07()` return the seed in `ans$seed`; without a
    seed in `set_algorithm_saom()`, this is the seed that was drawn, so the
    run can be repeated with `set_algorithm_saom(seed = ans$seed)`. Before,
    `siena()` wrote it nowhere.
  * `summary.sienaEffects()` has no argument `fileName` any more: it was
    accepted but ignored. Output goes to a file with
    `print(summary(myeff), fileName = ...)`, as before.
  * New argument `n1` of `set_algorithm_saom()` and
    `sienaAlgorithmCreate()`: the number of iterations in phase 1 (default
    `NULL`: 7 + 3p as before, 100 + 7p for GMoM). A longer phase 1 gives a
    more precise derivative matrix for phase 2. Before, this needed a run
    with `nsub = 0` and a large `n3`, followed by `prevAns`.

## Bug corrections

  * `multi_siena` with `nprewarm=0` made two pre-warming steps (`1:0`).
  * avDeg; sameXTransTrip and related effects with non-integer covariates;
    ML with `lrt = TRUE`; several errors in `multi_siena`; the `thetaBound`
    table marked only large positive parameters; and others listed in
    `dev/CHANGES_robert.md`.

  * `gwesp` and the `gwdsp` effects (`gwdspFF`, `gwdspFB`, the covariate
    and total versions) for two-mode networks: a shared-partner count of
    m (the number of second-mode nodes) read one place past the end of the
    table of weights. The tables now have m + 1 entries. Results could
    change only where they depended on the memory after the table.
  * Categorical covariate effects with negative values: `sameXInPop`,
    `diffXInPop`, `sameXInPopIntn`, `sameXInActIntn` (parameter 3 or 4),
    `homXOutAct2` and `sameXVInPop` stopped with "minimum of covariate is
    negative", also for `homXOutAct2` with a centered covariate (the
    default of `coCovar()`). For `sameXInPop` and related effects all
    integer values from -20 to 20 are categories (a maximum of 20 was
    refused too); for `homXOutAct2`, `sameXV` and `sameXVInPop` only the
    values from 1 on are categories, as defined in the manual, and
    `homXOutAct2` uses the original values of a centered covariate.
    `sameXV`, `sameXVInPop` and the other effects for two covariates are
    now also offered for covariates with negative integer values. Test in
    `tests/negative_categories.R`.
  * `multi_siena()` saved `PartialBayesResult.RData` in the working
    directory after phase 2 of the main iterations also for
    `saveFreq <= 1`, which according to the help page saves nothing. Test
    in `tests/multi_siena_one.R`.
  * Maximum likelihood with `prML = 2` (the "move" step) for a model with
    only a behavior variable crashed R (`dev/MAINTAINERS_robert.md`, 6.1).
  * `getEffects()` and `make_specification()` stopped for every data set
    with settings ("argument must be coercible to non-negative integer" in
    `describeTheSetting()`), since RSiena 1.3.12.
  * A settings model with one dependent variable and `cond` not given was
    estimated conditionally, which settings do not allow; it stopped after
    a long run with "Unlikely to terminate this epoch". The check meant for
    this never ran, and its message said the opposite. Settings models are
    now estimated unconditionally by default; `cond = TRUE` gives a clear
    error, and so does `maxlike = TRUE` (it stopped in the C++ code with
    "setting has not been terminated").
  * `getTargets()`, `actorTargets()` and the change contributions of
    `interpret_size()` ran in the parallel-testing mode, because
    `parallelrun = FALSE` was taken as "given". The results were the same
    in all checks (missing and structural ties, rate effects).

  * A memory leak in ML (`MLSimulation`, a ministep not deleted).
  * `set_algorithm_saom(localML = TRUE)` had no effect: the argument was not
    stored in the algorithm object that `siena()` uses.
  * `sienaGOF` set the diagonal of observed bipartite networks to 0 when the
    data have no missing or structural values (`sparseMatrixExtraction0`),
    so ties (i, i) were left out of the observed statistics.
  * Several elements were read by partial matching of `$` (for example
    `x$FRAN` read `x$FRANname`, `z$fix` read `z$fixed`, `z$dfra` read
    `z$dfras` when `z$dfra` was missing); now exact names. Results unchanged.
  * `interpret_size()` for a `sienaEffects` object is registered as an S3
    method and documented.
  * `multi_siena()` with `initgainGlobal = 0` (initial estimation without
    phase 2) stopped with "object 'startup_model' not found".
  * `multi_siena()` with `nwarm < 5` or `nmain < 5 + nwarm` made variables
    `nwarm` and `nmain` in the user's workspace (`<<-` in a function that
    is not nested); the values used were not changed, and still are not.
    Now `set_algorithm_mcmc()` and `multi_siena()` stop if `nmain < 5` or
    `nwarm < 0`, and `nwarm = 0` works: the warming loop was `1:nwarm`,
    which ran two steps for `nwarm = 0`.
  * Networks given as lists of sparse matrices: `sienaDataCreate()` stopped
    ("'x' must be an array of at least two dimensions", also in 1.6.14),
    because `colSums`, `rowSums` and `isSymmetric` of base R were used for
    the sparse matrices; now imported from Matrix. For maximum likelihood,
    `checkZeroChanges()` stopped for sparse networks and
    `checkImpossibleChanges()` did not check them; both now work on the
    sparse matrices (without making them dense).
  * The message for maximum likelihood about impossible changes from
    structural values left out the direct changes when there were also
    changes through a missing value.
  * `test_parameter()` for `multi_siena` results stopped with "object
    'ndigits' not found" when `ndigits` was given (as documented).
  * `test_parameter()` with a vector `tested`: the check for fixed
    parameters used the numbers of all parameters, rates included, so it
    missed fixed parameters (the test then failed in `chol()`); the list of
    used effects gave the numbers sorted and the names in the given order.
    With a matrix `tested` with row names, `print()` gave 0 for every sign
    pattern.
  * Starting values of a two-mode network given as sparse matrices were
    `NA` (rate and density) when a period had no lost ties, or no new ties.
  * Multi-group data: the starting value of the linear shape effect of a
    behavior variable was not limited to 3 (`tendency > 3/0`, i.e. `Inf`).
  * `print()` of an effects object with GMoM statistics and one dependent
    variable stopped with "undefined columns selected" (the column of the
    last table was taken by number); with endowment and GMoM effects the
    column `type` was shown twice. A selection of columns of an effects
    object (which keeps the class) could not be printed; it is now printed
    as a data frame.
  * `print()` and `print(summary())` of an effects object with `fileName`
    left the output diverted to the file after an error.
  * `RSiena:::actorTargets()` (actor statistics of a behavior variable, for
    multiple imputation) stopped when the data also contained a network
    (also in 1.6.14); it gave the C++ code only the effects of the
    behavior variable. It also copied all networks again for every actor.
  * When opening the report file failed, `siena07()` gave a second error
    on exit (closing a file that was not open), which hid the first.
  * `siena07()` and `multi_siena()` without a seed in the algorithm object
    removed the user's `.Random.seed`, so that `set.seed()` before the call
    had no effect and runs could not be repeated (`siena()` already kept
    it). They now draw their seed from the user's random number stream.
  * `multi_siena()` with `priorRatesFromData = 0` and `priorMu = NULL` gave
    the basic rates the prior mean 0 instead of the documented 2 (it was set
    before the positions of the rates were known).
  * `multi_siena()` stopped with "thetaBound in the call of siena07 should
    be set higher" when initial rate estimates of small groups were larger
    than 50; `multi_siena()` has no `thetaBound` and checks divergent
    initial estimates itself.
  * `siena()` and `siena07()` with `n3 = 1` stopped with "missing value
    where TRUE/FALSE needed" (in phase 3), and so did `simulate()` of a
    `sienaBayesFit` with `nsim = 1`, which also dropped the parameter row
    to a vector.
  * In the initialization of `multi_siena()`, a nonpositive diagonal
    element of the groupwise derivative matrix of a non-rate parameter
    set the row and column of another parameter (counted from the first
    effect instead of the first non-rate effect) to 0, and the replacement
    value went to the right parameter, which kept its other elements.
  * Generalized Method of Moments, phase 2: with
    `standardizeWithTruncation = FALSE` (set by hand in the algorithm
    object), phase 2 stopped with "object 'change' not found".
  * `print01Report()` (and `write_report()`):
    - "There are missing data for network variable ..." named the first
      networks (as many as had missing data) instead of the networks with
      missing data; the same for behavior variables.
    - The note on carrying missings forward was given only when the last
      observation had missing data, and a network after one with missings
      inherited it.
    - The percentage of missing values of changing dyadic covariates was
      the sum over the periods divided by the size of one period, rounded
      to an integer; now the percentage of all tie variables, without the
      diagonal, to one decimal, as for constant dyadic covariates.
    - Changing dyadic covariates that are constant ones turned into
      changing ones (multi-group data) were listed again.
    - With more than two files of composition change, "NA" was written
      instead of "files"; continuous behavior variables were counted as
      networks for the wording.
  * Output file of `siena07()`: with GMoM, the "(fixed)" label of a fixed
    parameter went to another row when a GMoM statistic came before it in
    the effects object, and with `simOnly` the estimates of the GMoM
    statistics were shown as well; continuous behavior variables were put
    under "Network Dynamics" without a "Behavior Dynamics" heading; "Error
    end of estimation algorithm" and the note on conditional estimation
    had no line end.
  * Output file of `siena07()`, conditional estimation: the "distances for
    simulations" were those of all dependent variables of the first group,
    with the period numbers repeated for each variable; now those of the
    conditioning variable in all periods of all groups (the values the
    simulations use). With GMoM, "in the network variable." was written
    twice; with unconditional estimation the "." (or "by the Generalized
    Method of Moments") was on a line of its own.
  * `MaxDegree` was checked against the observed outdegrees of the first
    group only; now of all groups.
  * Initial data description (`print01Report()` and the output file of
    `siena07()`): for non-directed networks in multi-group data, the
    number of edges of earlier groups was halved again for each later
    group; the messages "very low" and "very high" for a truncated initial
    density value were interchanged; the period in the warning about a
    great reversal of the network pattern was counted within the group;
    for continuous behavior the average changes were divided by the number
    of distinct values instead of the number of actors.
  * A cluster given by the user (`siena07(cl = )`, `siena(cl = )`) was
    stopped at the end, so that it could not be used again (the help page
    example then failed in `stopCluster(cl)`); it is now left running,
    as in `boot()`.
  * `siena(cl = )` kept `nbrNodes = 1`, and `siena07(useCluster = TRUE,
    cl = )` kept `nbrNodes = 2`, whatever the size of the cluster: the
    number of simulations per iteration and the scaling of the gain did not
    follow the cluster.
  * `siena()` with maximum likelihood stopped for any `MaxDegree`, also 0
    (the checks were made twice, the second time without `> 0`).
  * `estimate_onestep()` stopped when one parameter was not fixed.
  * `selectionTable()`: the statistic of `egoDiffX` used the uncentered
    ego value, while the effect uses the centered one; in
    `selectionTableWithMax()` also `egoPlusAltX` was wrong (2 x (alter -
    ego)). Both now use one function for the statistics.
    `selectionTable.norm()` passed `multiplier` to `levls.alt`.
  * `siena08()` with a list of fits named them "TRUE1" and NA; the
    summary counted the missing score tests as the valid ones and numbered
    the parameters of a project from 1 to the number of all effects.
    `funnelPlot()` took the effect name from all effects instead of the
    included ones. `meta.table()` labelled the rows with the effects of the
    first project; option 3 never noted score tests.
  * `interpret_size_dynamics()`: the relative importances of an interval
    were not the mean over its ministeps: the values were written into a
    table that was not emptied between intervals (values of the previous
    interval remained) and the sum was divided by its number of columns;
    only the first `n3` of the stored chains were used. Results change.
    Without `depvar` and with more than one dependent variable it stopped
    (depvar stayed NULL); `seed` was not used; `summary()` stopped (`x` not
    defined); `plot(staticRI = )` ignored the result of `interpret_size()`
    (it accepted only an older class) and left the graphical parameters
    changed.
  * `interpret_size()` for an effects object with `theta` (documented)
    always stopped with "ans is not a legitimate Siena fit object".
    `print()` of its result took the standard errors from the parameters,
    so the semi-standardized value of a fixed parameter was not NA.
    `plot()` of it stopped for fewer than 9 actors (0 legend columns),
    refused `actors` that were numbers but not integers, and left the
    graphical parameters changed.
  * `sienaAlgorithmCreate()`: `mult` given as an expression (`2*3`) or as
    a variable of the calling function was stored unevaluated; values of
    `behModelType` other than 1 and 2 were kept, although the warning said
    they were changed to 1 (also in `set_model_saom()`); `MaxDegree = 0`
    with `maxlike` gave a warning. `set_algorithm_saom()` now refuses
    `findiff` with `maxlike`, as `sienaAlgorithmCreate()`.
  * `print.sienaFit()` stopped for an expression with `%>%`;
    `summary()` of a fit with a score test whose p-value is NA stopped
    (it wrote to a file `outf` that does not exist there);
    `sienaFitThetaTable()` (print, xtable) took the standard errors from a
    variable `ses` elsewhere when the fit has no covariance matrix;
    `xtable()` of a fit wrote carriage returns instead of `\rule` and
    `\relax` in the LaTeX code.
  * `TriadCensus()` was wrong when all actors had the same number of
    neighbors (for example a cycle): `apply()` then gave a matrix instead of
    a list.
  * `sienaGOF()` stopped with "subscript out of bounds" for one period other
    than the first (`period = 2`), with "the condition has length > 1" for
    an auxiliary function written out in the call, and for an auxiliary
    function with one statistic; with `robust = TRUE` the score-test part
    gave the result of `cov.rob()` (a list) to `ginv()`.
    `descriptives.sienaGOF()` with `key` stopped when some statistics were
    not shown (variance 0).
  * `sienaGroupCreate()`: the similarity mean of a changing covariate
    (`vCovarSim`, used for `simX` and related effects) was computed for the
    covariate at the same position in each data set, so for the wrong
    covariate when the data sets gave their covariates in a different
    order; the attribute `poszvar` of behavior variables was removed
    (misspelled name).
  * `sienaDataCreate()`: for a bipartite network without ties in a wave the
    number of ties, density and average degree were NA; a node set not in
    `nodeSets` gave a warning followed by a subscript error, now a clear
    error.
  * `write_report()` stopped with "the condition has length > 1" for a long
    expression as data argument, and for piped data also when `outputName`
    was given (the error asked for it).
  * The warning about a non-invertible derivative matrix after phase 3 was
    never written to the output file (`x$errorMessage.cov` was read, which
    does not exist, instead of `z$errorMessage.cov`).
  * Generalized Method of Moments with one estimated parameter apart from
    the GMoM statistics: the row normalization in phase 1 used `diag()` of
    one number, which is an identity matrix of that size.
  * `multi_siena()` with the data of one group (not from
    `make_group_rsiena()`) stopped with "$ operator is invalid for atomic
    vectors"; it now estimates the group (see Functionality), and says
    what it needs for other data.
  * `summary()` of a `sienaBayesFit` with `nfirst`, or of an intermediate
    save, ran its notes together on one line.
  * `multi_glue()` could not glue runs with `priorRatesFromData = 1`
    (data-dependent rate priors, as with 2), checked `anyPriorEta` of the
    first object twice, and the error about the prior also listed the
    differences it had only warned about.
  * The internal `protectedInverse()` (Wishart draws in `multi_siena()`)
    stopped with "object 'xinv' not found" when `chol()` failed but no
    eigenvalue was below `delta0`.
  * `multi_siena()` with `nSampConst = 0` said "nSampConst increased to 1"
    but made two steps for the constant parameters in every iteration
    (a loop over `1:0`).
  * Structural zeros (value 10) of two-mode networks given as sparse
    matrices were not structural in the simulations, which could create
    ties there; estimates differed from those for the same data as an
    array. A sparse dyadic covariate, or a sparse two-mode network, with
    one entry left (after removing the diagonal or the zeros) stopped with
    "incorrect number of dimensions".
  * `update_theta()`, and `siena07()` with `prevAns`, stopped for fits
    without the element `gmm` (from versions before the GMoM).
  * The message for `targets` of the wrong length in `siena07()` printed
    the targets instead of their number.
  * `influenceTable()` and `interpret_influence()`: `levls.alt` with
    another length than `levls` stopped with "number of items to replace
    is not a multiple of replacement length". The `avSim` and `totSim`
    terms were centered by the mean similarity over all pairs of actors,
    not by the mean over the ties of the network, as the model does; this
    shifted all cells by a constant (contrasts were right).
    `influenceTable.se()` expected the weight matrix with rows for ego,
    while the cells are taken with rows for alter (as in the table).
  * Bridge sampling in phase 3 of maximum likelihood (experimental options
    `lrt` and `bridge1` or `thermo`) used `entropy()` of `sienaRI()`
    (one minus the entropy) instead of the normalized entropy of the
    importance weights, a function with the same name; that one is now
    `weightsEntropy()`.
  * `effectsDocumentation()` opened the HTML file with a malformed
    `file://` address on Windows (and a wrong one for an absolute
    `filename`).
  * `getEffects()` for data objects from before 1.4.10: the check for
    `lowIntegers` of the second covariate used the centering of the first.
  * `plotPostMeansMDS()` with `method = 2` or more used the square of the
    sum of the differences as dissimilarity, not the sum of the squares.
  * `extract_posteriorMeans()` without varying parameters stopped
    (`1:0`); `extract_sienaBayesFit()` with a wrong `extracted` now stops
    at once with the choices instead of a warning and `NULL`.
  * `multi_siena()` opened the debugger (`browser()`) when acceptance rates
    or scale factors became NA; now it stops with an error that says what
    happened, or warns.
  * An included unspecified interaction without the effects that interact
    (for example `includeEffects(eff, unspInt)`) gave "R_ExternalPtrAddr:
    argument of type NILSXP"; now an error that points to
    `includeInteraction()`. The names of interactions are written back to
    the same rows they were read from.
  * `siena_table()` for `sienaBayesFit` objects filled the column of
    between-group standard deviations with a logical vector as a negative
    index: the rows without one got a formatted NA, and a section without
    such rows would have stayed empty.
  * `options(warn = -1)` in phase 1, phase 3, `sienaTimeTest()` and
    `sienautils.r` is replaced by `suppressWarnings()`: after an error or
    interrupt in between, warnings stayed off for the rest of the session.
  * Scores for two-mode networks read the network cache one element past
    its end for the no-change option (`NetworkVariable::accumulateScores`).
    The values read did not change the scores, but R sessions that ran
    many simulations for a two-mode network could crash (test
    `bipartite_scores.R`).
  * `siena07()` with `returnChangeContributions = TRUE`: the C++ code set
    an attribute on a null pointer for ministeps of another type than
    network or behavior (or whose variable had no effects), and on an
    unprotected R object for the others. No test: such ministeps do not
    occur in the simulations, and the unprotected object was only at risk
    if the garbage collector ran at that moment.
  * The C++ function `getChainProbabilities` (maximum likelihood) read
    outside the chain store for an index below 1 or NA; now an error. No
    test: R always passes a valid index.
  * The density used for the maximum likelihood proposals for missing
    values of a one-mode network counted the diagonal as observed, and
    that of a two-mode network subtracted it; now `n(n-1)` and `n m`
    possible ties. Maximum likelihood results with missing ties therefore
    change (another random path; in `tests/newparallel.R`, test 14, by 0.1
    to 0.4 standard errors). No separate test: the proposals are random
    and their acceptance makes up for the difference.
  * Continuous behavior variables with only negative values: the C++
    maximum started at the smallest positive number instead of the lowest
    one, so the maximum was 0 and the range too large; this changed the
    similarity in network effects such as `simX` with that variable (test
    `continuous_range.R`). The same start value of constant and changing
    covariates is corrected too; there it made no difference, as their
    range comes from R and the categorical effects need values of 0 or
    more.
  * Maximum likelihood with missing behavior values: looking up the
    observed distribution of a value that was not observed at that wave
    inserted it into a map shared by the chains, which run on several
    threads with `nbrNodes > 1`. No test: a data race does not show
    reliably.

## Messages
  * `includeEffects()` with `parameter`, `initialValue` or `random` also
    reported their values as short names not found; now only the warning
    that they have no effect. With `type = "gmm"` it stops before changing
    anything, also when no effect matches. `setEffect()`: "Effect not
    unique" gives the effect numbers. `includeInteraction()` with
    `parameter` gives that error, not "need exactly two or three effect
    short names". `includeGMoMStatistics()`: errors without line breaks.
  * `transformScript()` stopped for a call of `siena07()` with `cl`, and
    replaced only the first occurrence of an old function name in a line.
  * `coDyadCovar()` with one node set stopped with "missing value where
    TRUE/FALSE needed" (`varDyadCovar()` accepted it).
    `as_covariate_rsiena()` for a list of sparse matrices checked whether
    the first two matrices had the same number of rows instead of whether
    they are square (so non-square one-mode covariates were accepted), and
    stopped for a list of one matrix.
  * `summary()` of a `sienaBayesFit` object returns the summary object,
    which is printed by its print method, as `summary()` of other fits; it
    printed itself and returned the object invisibly, so that
    `s <- summary(fit)` printed as well. `nfirst` and `allGroups` are kept
    in the summary object for the print.
  * `test_time()` with basic rate effects among the effects of the fit
    (unconditional estimation): fixed effects were tested, and
    `excludedEffects` (numbered as in the print of the fit) excluded other
    effects than the ones given. Results change in that case. The name of
    the fit in the summary was "x".
  * `test_parameter()`: `method = "all"` (documented) stopped, and
    `tested = "all"` stopped; both now test all estimated parameters (the
    latter would have included the fixed ones). A logical `tested`
    (documented) was used as numbers.
  * `write_result()`: the table and the message named the object "x"
    (now the name given, as for the file name).
  * `print()` of a data object: "uponly" and "downonly" without quotes;
    "networks A and B" (was "andB"). `print()` of an algorithm object
    showed the number of subphases twice.
  * `plot.sienaGOF()`: the note about statistics not plotted is a message
    (was printed with `cat`).
  * `sienaDataCreate()`: the message about the `atLeastOne` constraint
    named `sienaDataConstraint`; now `make_constraint`, as the others.
  * GMoM: clearer errors when `gmm = TRUE` without GMoM statistics, or
    GMoM statistics without `gmm = TRUE`.
  * `print01Report()`: "constant dyadic covariate(s)" instead of "dyadic
    individual covariate(s)"; with an effects object as second argument the
    explanation is part of the error, no longer printed before it.
  * The tables of changed effects of `includeEffects()`, `setEffect()`,
    `includeInteraction()`, `includeGMoMStatistics()`, `includeTimeDummy()`
    and `set_effect()`, `set_interaction()` are messages, so that
    `suppressMessages()` silences them (`verbose = FALSE` still does).
    They no longer go to stdout, `capture.output()` or `sink()`.
    `includeTimeDummy()` shows the changed effects as `includeEffects()`
    does (it printed all columns of the effects object) and has a
    `verbose` argument.
  * Progress output and diagnostics that were written with `print()` are
    messages (new internal `sienaPrint()`, which shows the same text), so
    that `suppressMessages()` silences them and they do not end up in
    `capture.output()` or `sink()`: in `multi_siena()` the covariance
    matrix Sigma of every iteration, "end of (pre-)warming", the initial
    global estimates and the tables before errors; in `siena07()` the
    parameters beyond `thetaBound` and given `targets`; in
    `influenceTable()`, `selectionTable()`, `siena08()`, `funnelPlot()`
    and `sienaGOF()` (missing values). `influenceTable.se()` and
    `selectionTable.se()` return the standard error instead of printing it.

  * The error "total probability non-positive" is replaced by a message
    for users: it names the network, actor and period, the effect
    responsible (a parameter that is infinite or not a number, or an effect
    that gives such a value for a tie), the largest parameters at that
    moment, and what to try.
  * Behavior variables give a similar message when the probabilities of
    their changes cannot be computed; before, such a simulation went on
    without an error.
  * Short names that match no effect: `includeEffects()`, `set_effect()`
    and `includeGMoMStatistics()` give a warning that says what may have
    been meant (the same short name with another type, `interaction1` or
    `interaction2`, or for another dependent variable, or similar short
    names, "did you mean transTrip?"); before, no warning, and a misspelled
    name among correct ones was ignored. With `verbose = TRUE`, the effects
    that were changed are printed in blue and the names not found in bold
    orange (colors of Okabe and Ito, which can be told apart with color
    vision deficiency; each part also has a heading). Colors only where the
    console shows them; `options(RSiena.color = FALSE)` or the environment
    variable `NO_COLOR` turns them off. `setEffect()` gives the details and
    the hint in its error instead of printing them before "Effect not
    found".
  * Eight error messages lacked a space between two parts ("possible
    withmaximum"); a message named `as_dependent_siena()` instead of
    `as_dependent_rsiena()`; "differen-same" in an error of the C++ code.
  * Progress output and notes that were written with `cat()` (about 250
    places, for example in `siena()`, `sienaGOF()`, `multi_siena()` and the
    data checks) are messages, so that `suppressMessages()` silences them;
    the text is the same. Print and summary methods and output files still
    use `cat()`. Text printed with `cat()` just before an error is part of
    the error now, and "Warning: ..." lines are warnings.
  * `includeInteraction()` errors name the short name, type and
    interaction variables that were looked for, with a hint as for
    `includeEffects()`.
  * `siena08()` says that all fits have the same estimate for an effect
    (it stopped with "'xmin' not less than 'xmax'").
  * Errors for continuous unspecified interactions say "continuous" instead
    of naming behavior variables.
  * The C++ code no longer prints each setting ("universal universal up")
    when the data are set up. Settings in the wrong order give an error
    that says which order is needed (universal first, primary second).
  * The data report gives the joiners and leavers option of each node set;
    before, all options were printed on one line without the node sets.

## Documentation

  * Manual (sections 7.3.3, 7.4 and 7.13) and the help pages of `siena()`
    and `set_algorithm_saom()`: phase 2 with `nbrNodes = m` multiplies the
    gain and divides the subphase lengths by min(sqrt(m), 2), not by m
    (changed in 1.7.0; the documentation still described the old rule);
    `nbrNodes` runs threads, without `useCluster` or `initC`; a cluster
    for several machines is given in `cl`.
  * The example of `print.sienaBayesFit()` uses `nmain = 60` (was 100), so
    that it runs within the 5 seconds R CMD check allows.
  * `siena07()`: a cluster given by `cl` is not stopped; the example stops
    it.
  * Typos in ten help pages and in comments (found with a spell check of
    comments, strings and help pages); the CITATION file used both URLs of
    `DESCRIPTION` as one URL; `\doi{}` in `multi_siena.Rd`; the example of
    `siena_table()` writes to a temporary file.
  * `includeTimeDummy()`: time dummies work for behavior effects too
    (implemented in 2011; a note in `sienaTimeTest()` said they did not),
    with an example on the help page.
  * `plot.sienaMeta()`: the default of `which` on the help page matches the
    code; the example of `print.sienaBayesFit()` gives the right number of
    iterations.
  * `dev/MAINTAINERS_robert.md`: points for the maintainers, among them
    effect definitions in which the manual, the effect name and the C++ code
    differ (`outAct.c` endowment, `cycle4`, endowment variants of
    `degAbsDiffX`), and the TODO notes in the code that need a decision.

## Coding
  * C++, simulation and maximum likelihood code (no change of results):
    `MLSimulation::createEndStateDifferences` no longer loops forever on a
    structurally fixed tie that differs between the simulated and the
    observed end state (as fixed before in `Chain`; `siena07` refuses
    such data for maximum likelihood, so this was not reached), and checks the
    structural values of the behavior of the actor, not of the loop
    counter; `BehaviorVariable::setLeaverBack` set the value of the leaver
    n times; `BehaviorVariable::accumulateDerivatives` gathers the effects
    once instead of looking them up for every pair;
    `Model::settingRateParameter` checks that the setting exists;
    `GeneralTieIterator` handles the symmetric difference in `init` and
    throws a standard exception; `SqrtTable` and `LogTable` check the
    lower bound of the argument; names of objects and effects are
    returned by reference instead of copied; dead members, unused
    declarations, duplicate includes and commented-out debugging code
    removed (`NetworkChange`, `BehaviorChange`, `MiniStep`, `Chain`,
    `MLSimulation`, `Random`, `DiffusionRateEffect`,
    `StructuralRateEffect`, `ContinuousVariable`).
  * C++, generic alter functions (no change of results):
    `AlterFunction`'s simulated-state `initialize` now calls the observed-
    state version instead of doing nothing; `NetworkAlterFunction` checks
    the network also in the observed-state `initialize`; the distance-2
    covariate functions no longer keep their own copies of
    `lexcludeMissing` and `loutgoing`; `DoubleCovariateCatFunction`
    (`sameXVInPop`) keeps its tie counts per category while the network
    does not change instead of counting all ties for every ego;
    `EgoFunction` computes its value once per batch; `DegreeFunction` uses
    the tie count; `CovariateDegreeFunction`, `DoubleOutActFunction` and
    `MixedTwoStepFunction` share code instead of duplicating it; the
    unused "different value" branch of `SameCovariateOutTiesFunction` used
    in-ties; dead members and commented-out code removed.
  * C++: `Data` did not delete the networks of the primary settings
    (`lsimVariableData`), a memory leak per estimation with settings; the
    covariate setup read the similarity means per network from
    `simMean`, a vector of length 1, instead of `simMeans` (past its end
    for the second and later networks; the stored values are never used); `NetworkLongitudinalData` initializes its
    arrays of networks, so that it can be deleted before its properties
    are calculated; `Model` deleted the setting rate parameters of only
    the first setting of each network (a leak with several settings);
    the maximum likelihood chain (`Chain::connect`,
    `createInitialStateDifferences`) did not move on past a structural tie
    that changed (an endless loop; R stops such data with "Impossible
    changes") and checked structural behavior values for the step number
    instead of the actor (past the end of the array for changes larger
    than the number of actors; R sets no structural behavior values);
    `State` cannot be copied (a copy would delete its networks twice);
    `EpochSimulation` no longer dereferences a null pointer for
    conditional estimation with a continuous variable (R does not allow
    it). No tests: none of these changes what R gets.
  * C++ effects that allocated helper arrays in `initialize()`, which runs
    for every simulated period, without deleting those of the previous
    period (memory leaks growing with the number of simulations): the
    categorical covariate effects (`CatCovariateActivityEffect`,
    `CatCovariateDependentNetworkEffect`, `SameCovariateInTiesFunction`,
    `DoubleCovariateCatFunction`), `IndirectTiesFunction`,
    `MixedThreeCyclesFunction`, `MixedDyadicCovThreeCyclesFunction` and
    `OutActDoubleDistance2Function`. No test: the results are the same.
  * `StatisticCalculator`: the copies of the networks of simulated
    variables (made when they have missing or structural ties) were not
    deleted; the setting distances were stored as integers, which cut the
    fractional counts of the hidden option `normSetRates` (with the default
    every count is an integer, so nothing changes); an unknown setting name
    is now an error instead of an invalid read. No test: the leak is not
    visible from R, and `normSetRates` cannot be set through the
    documented interface.
  * `MLSimulation::cancelDiagonalMiniStep` for non-simple rates: the
    Metropolis-Hastings factor used sqrt(sigma2 / (sigma2 + rr^2)), that
    of an insertion, instead of sqrt(sigma2 / (sigma2 - rr^2)), which its
    exponent and all other steps use. No test: maximum likelihood refuses
    rate effects other than the basic rates ("Non constant rate effects
    are not yet implemented"), so this path is not reached now.
  * Phase 1: the derivative matrix from scores and deviations is one matrix
    product instead of a loop over iterations and waves (with
    `colMeans()` of the whole arrays twice for every wave); the same values
    to rounding (1e-15), 0.1 s to below 0.01 s for 4000 x 2 x 60.
  * `plotPostMeansMDS()`: the sign of each MDS dimension, which is
    arbitrary, is fixed (largest absolute coordinate positive), so the
    output no longer depends on last-bit differences; the Mahalanobis
    distances are computed with `mahalanobis()` per row instead of a
    quadratic form per pair.
  * `print01Report()`: the structural values were counted twice.
  * `getRSienaRDocumentation()` reads the source files in R instead of
    calling `grep` through the shell (not available on Windows as a rule).
  * `siena()` and `write_report()`: `deparse1()` for the name of the data.
  * `sienaDataCreate()`: the similarity means of covariates and behavior
    (`rangeAndSimilarity()`, `calcCovarDist2()`) are computed from sorted
    values and matrix products instead of a loop over all pairs of actors;
    the four copies of the `balmean`/`structmean` computation are one
    function.
  * `sienaGOF()`: the auxiliary function is called once for the names of
    the statistics (was twice); the sums over the simulations in the score
    test part are matrix products. `OutdegreeDistribution()` and
    `IndegreeDistribution()` use `rowSums`/`colSums` on the sparse matrix.
  * `fixUpEffectNames()`: one function for the checks of network, behavior
    and continuous interactions (were three copies).
  * Output file of `siena07()`: network and behavior effects are separated
    by their type instead of by searching the text for the number of the
    first behavior effect.
  * Phase 3 with `lessMem = TRUE`: the sum of the products of scores and
    deviations is one `crossprod()` instead of a loop over waves
    (bit-identical in the examples tried).
  * The examples of `dev/verify/run_examples.R` give identical results
    (to 1e-10) before and after the changes of this review.
  * `siena08()`: the root finder of the confidence intervals evaluates the
    profile deviance (an `optimize()`) once per end point instead of up to
    three times.

  * Compared with RSiena 1.6.14 on the same models: the method of moments
    3 to 4 times as fast for 50 actors and 7 to 12 times for 300 actors,
    maximum likelihood and `multi_siena` about 4 times (5 times after
    `install_lto()`), with the same estimates (`dev/verify/compare_1614.R`;
    `dev/CHANGES_robert.md` 22).
  * Ties are stored in sorted vectors instead of `std::map` (`TieList`);
    `NetworkCache` resets only the entries of the previous ego. Results
    identical; ML on s50 about 1.3 times as fast, `multi_siena` 1.1 to 1.6
    times.
  * ML steps without scores no longer compute the chain probabilities they
    do not use.
  * Faster inner loops (exp of the tie flip logits vectorized, faster exp
    and log, hash map for the options of ML chains, fewer allocations and
    thread-local lookups per ministep): another 15 to 18% for the method of
    moments, ML and `multi_siena`; estimates identical in the checks.
  * The tie flip contributions are stored per effect instead of per alter,
    so that they are written and read contiguously: method of moments for
    n = 300 about 10% faster, n = 50 unchanged; results identical.
  * On processors with AVX2, the exp of the tie flip logits and the sums of
    the evaluation logits use four doubles per operation, chosen at run
    time (`RSIENA_NO_AVX2` turns this off). Results identical; ML 6% faster,
    the method of moments 3%.
  * Array allocations from an `int` size check that it is not negative
    (`arrayCount`); this removes 11 warnings of gcc with link-time
    optimization.
  * `dev/profile`: a sampling profiler for the C++ code on Windows, for the
    build of `install_lto()`.
  * `seq(along = x)` replaced by `seq_along(x)` (109 places);
    `ltoTraining()` written so that `R CMD check` finds no undefined
    variables.
  * `1:length(x)`, `1:nrow(x)` and `1:ncol(x)` replaced by `seq_along(x)`
    and `seq_len()` (147 places; they differ only for empty objects).
    38 unused local variables removed. Local variables with the names of
    base functions (`max`, `sum`, `sub`, `t`, `table`, `all`, `args`,
    `scale` and others) renamed to say what they hold, for example
    `max_progress`, `sum_values`, `negative_diag` (about 230 places); names
    that are the package's own terms (`effects`, `data`, `df`, `use`,
    `line`) are kept. The 192 uses of `<<-` were checked: all write to an
    enclosing function or the package's own state, except the two in
    `multi_siena()` above. Results unchanged.
  * `fixUpEffectNames()` (called by `getEffects()`, `includeEffects()`,
    `includeInteraction()` and others) replaces `#` in the effect names on
    the columns instead of row by row: 60 times as fast for an effects
    object of 1,131 rows. The start of `multi_siena()`, which calls it twice
    per group, is faster: the example of `print.sienaBayesFit()` takes
    3.4 s instead of 5.7 s. `includeInteraction()` for an effects object
    of 22,074 rows (three networks, two behaviors, eight covariates) takes
    0.06 s instead of 5.3 s. Names identical.
  * `sienaGOF()` with missing or structural values computes the observed
    missing and structural ties once per variable and period instead of for
    each statistic; results identical.
  * `vapply()` instead of `sapply()` for the log-likelihoods in
    `maxlikec()`; commented-out code removed (91 lines in
    `NetworkVariable.cpp`, blocks in `initializeFRAN.r`,
    `printDataReport.r` and `sienaTimeTest.r`); the
    TODO notes that could be settled replaced by an explanation (for
    example why `TwoPathTable` uses templates); the basic rate parameter of
    a period outside the range is an error instead of a write past the
    array.
  * The C++ code compiles without warnings with `-Wall -Wextra
    -Wshadow=local -Wnon-virtual-dtor -Woverloaded-virtual
    -Wduplicated-branches -Wnull-dereference` (130 before): `using`
    declarations where a class overrides one overload of `initialize()` or
    `endowmentStatistic()` and hid the other (106 declarations), a copy
    assignment for `IncidentTieIterator`, virtual destructors for
    `Covariate` and `IntAlterFunction`, renamed local variables that hid
    another (33), one statement instead of two identical branches
    (`XRecip`, `totGwdspFFAlt`; see `dev/MAINTAINERS_robert.md` 1.7, 1.8),
    and the registration of the C++ functions without casts between
    incompatible function types. Results unchanged.
  * Tie values of networks with at most 262,144 cells (512 x 512 actors) are
    also kept in a matrix, so `tieValue()` is one memory access instead of a
    search in the sorted list of ties; the matrix is updated per tie, so
    copying and clearing a network still take time proportional to the
    number of ties. The casts per ministep in the simulation and the ML
    steps are `static_cast` where the type is known, and the existing
    virtual functions `networkVariable()` and `behaviorVariable()` where it
    is tested, instead of `dynamic_cast`. Estimates identical; ML on s50 5 to
    7% faster, the method of moments up to 5%.
  * The scores of diffusion rate effects were computed once per rate effect
    of the variable, in a second loop around the first; now once.
  * `getEffects()`: dead code removed (the variable `tr`, always `TRUE`,
    and the branches it switched off; an empty `if`, an empty loop,
    repeated assignments); the condition for the unspecified interaction
    rows of networks, which was always true, is replaced by a comment that
    they are always needed. The effects objects are identical.
  * `multipleBayesTest()`: the posterior distances are computed for all
    draws at once, and the sign patterns by one comparison per pattern,
    instead of a function call per draw.

  * Added `BehaviorEffect::resolvedValue(actor, nc)` and
    `CovariateDependentNetworkEffect::resolvedValue(actor, nc)`, helpers
    that resolve a stored actor/covariate value to its centered or
    non-centered form depending on an `nc` flag, and switched all effect
    classes with such a flag to use them instead of duplicating the
    centering logic inline. Note that `BehaviorEffect::value()` returns
    the non-centered value while `CovariateDependentNetworkEffect::value()`
    returns the centered value (opposite conventions for the same method
    name); this is called out in a code comment but worth keeping in mind
    before extending either further.

## Package
  * `src/sources.list` restructured to a multi-line, more easily
    editable format; `update_sources_list.sh` / `update_sources_unix.sh`
    scripts added to regenerate it automatically, and `configure` /
    `configure.ac` / `configure.win` / `Makevars` updated accordingly,
    avoiding a build-time dependency on shell globbing
    (see Writing R Extensions on `Makevars`).
  * GitHub workflows: the actions that ran on the deprecated Node.js 20
    now use versions that run on Node.js 24: `actions/checkout@v5`,
    `actions/upload-artifact@v6`, `actions/download-artifact@v7`,
    `softprops/action-gh-release@v3`.

## Tests

  * `tests/install_lto.R`: the settings, source and version checks of
    `install_lto()` (without compiling).
  * `tests/algorithm_settings.R`, `tests/gof_bipartite.R`,
    `tests/siena_seed.R`, `tests/multi_siena_start.R`,
    `tests/print01Report.R`, `tests/data_report.R`, `tests/user_cluster.R`,
    `tests/selection_table.R`, `tests/meta_siena.R`, `tests/data_create.R`, `tests/include_effects.R`, `tests/gof_functions.R`, `tests/algorithm_create.R`, `tests/print_fit.R`, `tests/interpret_size.R`, `tests/interpret_size_dynamics.R`, `tests/write_result.R`, `tests/test_parameter.R`, `tests/time_test.R`, `tests/covariate_create.R`, `tests/transform_script.R`, `tests/multi_siena_one.R`, `tests/trans_med_trip_x.R`, `tests/constraint_behavior.R`, `tests/constraint_network.R`, `tests/diversity_effects.R` and new checks in `tests/set_effect.R` for the
    corrections above.
  * `tests/data_setup.R` (settings and composition change),
    `tests/gof_cache.R` (two data sets with variables of the same name) and
    `tests/time_dummy.R` (time dummies for behavior effects).
  * `tests/ml_move.R`: ML with `prML = 2` and only a behavior variable.
  * `tests/rate_effects.R`: rate effects against RSiena 1.6.14 (method of
    moments): RateX, outRate and inRate for a network, and RateX, outRate
    and avExposure for a behavior variable. Targets exact; simulated
    statistics at fixed parameters and the rate derivatives within the
    Monte Carlo error (identical on Windows x86_64).
  * `tests/multi_siena_start.R`: `nwarm = 0`, and the stops for `nmain < 5`
    and `nwarm < 0`; `test_parameter()` with `ndigits` and with a named
    matrix; `plotPostMeansMDS()` with `method = 3`.
  * `tests/sparse_data.R`: sparse networks against dense ones (data,
    impossible and zero changes, estimates).
  * `tests/effects_creation.R`: `WXX` with a changing dyadic covariate;
    starting values of a sparse two-mode network; `print()` of effects
    objects with GMoM statistics and of a selection of columns.
  * `tests/actor_targets.R`: `actorTargets()` with a network in the data;
    closing the report file twice.
  * `tests/siena_seed.R`: `set.seed()` before `siena07()`;
    `tests/multi_siena_start.R`: `set.seed()` before `multi_siena()`,
    `nSampConst = 0`, no output on stdout under `suppressMessages()`, the
    prior mean of the rates with `priorRatesFromData = 0`, `multi_glue()`
    with `priorRatesFromData = 1`, `protectedInverse()`, `simulate()` with
    `nsim = 1`, data of one group, `summary()` with `nfirst`;
    `tests/siena_seed.R`: `n3 = 1`.
  * `tests/effects_creation.R`: GMoM estimation without
    `standardizeWithTruncation`.
  * `tests/set_effect.R`: the include and set functions write nothing to
    stdout, and nothing under `suppressMessages()`.
  * `tests/phase1_derivative.R` (new): the derivative matrix of the
    groupwise initial estimation of `multi_siena()` with a nonpositive
    diagonal element.
  * `tests/sparse_data.R`: structural zeros of a sparse two-mode network;
    a sparse dyadic covariate with one entry. `tests/effects_creation.R`:
    `update_theta()` with a fit without `gmm`.
  * `tests/influence_tables.R`: influence table cells for unequal `levls`
    and `levls.alt`; `tests/bridge_sampling.R`: the entropy in bridge
    sampling.
  * `tests/endowment.R`: the target and the actor statistics of `outAct.c`
    as an endowment effect (fails before the correction above).
  * `tests/newparallel.R` uses `tested = NULL` in `test_gof()` instead of
    `test = NULL`, which only worked by partial matching.

# RSiena 1.6.15 (2026-12-10)

## Package

  * `DESCRIPTION`: website added to `URL`, and `Config/Needs/website` added.
  * `inst/CITATION`: added missing comma, and corrected Boitmanis' first name
  * Logo now also available in `man/figures/logo.png`, and added favicons
  * `NEWS.md` restructured
    - Each release date is in the version heading
    - Subheadings `Changes in RSiena` were removed
    - Section names were standardised (Effects, Functionality, 
      Bug corrections, Messages, Documentation, Coding, Tests, Package)
  * `.github/CONTRIBUTING.md` updated with more recent guidelines
  * Improved the Github CI workflows:
    - Pull request workflow (`prchecks.yml`) checks `README.md` corresponds to `README.Rmd`
    - Release workflow (`pushrelease.yml`) tags each release with the `DESCRIPTION`'s version, 
      instead of a patch increment of the newest tag
    - Release workflow attaches the manual to each GitHub release here:
      <https://github.com/stocnet/rsiena/releases/latest/download/RSiena_Manual.pdf>
    - Release workflow builds the website and deploys it to `gh-pages` branch
  * `README.md` is now generated from `README.Rmd`
    - It includes a short introduction to the SAOM, a table of contents, 
      an example that is run when the README is knitted (closes #66), 
      a section on documentation and help with introductory reading, 
      one installation section, a citation section that recommends `citation("RSiena")`, 
      and a section about the project and its funding.
  * New pkgdown website at <https://github.com/stocnet/rsiena/wiki>
    - Configuration is in `pkgdown/_pkgdown.yml`
    - Built using colours taken from the RSiena logo
    - Function overview on the website groups help pages by task:
      making data, specifying, estimating, testing, interpreting,
      meta-analysis, and data sets
    - Navigation bar links to the scripts, the manual,
      related stocnet packages, and pages of the RSiena wiki
      (literature, applications, data sets, workshops, research projects),
      which can be updated without a new release of the package
  * Added first few articles based on scripts from the Oxford website, 
    using new function names in `vignettes/articles/`:
    - *Getting started with RSiena*
    - *Specifying and estimating a model*
    - *Co-evolution of networks and behaviour*

## Functionality
  * New function `combi_sienaFit` with `print` method.
  * In auxiliary functions `AC_Moran` and `AC_Geary`,
    rounding of the final results to 3 decimals was dropped.

## Note about previous bug 
  * in `RSiena` version 1.3.9 and earlier, 
    for some (not all!) multivariate data sets and model specifications, 
    even when a given seed is specified in the algorithm, 
    there may be estimation results that can be randomly different. 
    This seems to be not the case any more in version 1.3.10 and later. 
    Differences were noted for ordered and signed multivariate data. 
    Perhaps there are no differences in the case of multivariate data 
    without constraints.

## Bug corrections

  * `set_effect` with a list of effects ignored `include = FALSE`,
    so that the effects stayed included. It now passes `include` on
    to `includeEffects`.
  * A changing covariate (`varCovar`) with a period that has only missing
    values (for example, a variable that was not measured at the first wave)
    gave warnings `no non-missing arguments to min/max` in
    `make_data_rsiena`, and a range of `Inf`/`-Inf` for that period.
    The range for that period now is `NA`, with no warning
    (`addAttributes.varCovar`). `selectionTables` ignores such periods.
  * `write_result` with `fileName=""` did not write to the console.
    This was corrected.

## Coding
  * condition `(grepl("%>%|\\|>", object))` replaced by 
    `(grepl("%>%|\\|>", object[[1]]))` everywere (all objects)
    to allow constructions such as `print(object <- operation)`
    distributed over 2 or more lines.
  * In the body of `siena`, added
    `class(x) <- "sienaAlgorithmSettings"`
    for component `x` of the `sienaFit` object produced.
  * In the body of `siena`, also added `nbrNodes` 
    as a component of `x`. 

## Help files
  * `igraphNetworkExtraction` in help page for `test_gof_auxiliary`
    updated for `igraph` version (use `graph_from_adjacency_matrix`).

## Tests

  * New test `tests/varcovar.R` for a changing covariate with a period
    of missing values only.
  * New test `tests/set_effect.R` for `set_effect` with a list of effects
    and `include = FALSE`.

# RSiena 1.6.14 (2026-10-22)

## Functionality

  * Multi-group option (`make_group_rsiena`) now available for models
    with continuous behavior variables, with parameter starting values
    based on one fit to all groups.
  * The option `splitDepvars` in `set_algorithm_saom`, introduced in version 1.6.3,
    was rolled back and does not exist any more.

## Bug corrections

  * Analytic Phase 1 derivatives of the feedback statistic for continuous
    behavior variables in `updateDerivativeSde` corrected (it used the
    behavior at the end instead of at the start of the period).
  * There was an error when using multiple processors and maximum likelihood
    estimation. This was corrected by using `clusterApply` instead of
    `parRapply`  in `maxlike.c`.

## Tests

  * New test in `tests/newparallel.R` for multi-group data with a
    continuous behavior variable.
  * Simulation of continuous behavior data in `test16` of
    `tests/newparallel.R` corrected.

# RSiena 1.6.13 (2026-10-02)

## Effects

  * Effect `WXX` for two-mode networks corrected.
  * New effect `WXZX` (contributed by Harald Waxenecker).
  * New effect group `dyadFirstSecondBipartiteObjective`.
  * Effects  `outPop.c`, `outPopSqrt`, `outPopMore`, `outPopSqrtMore`,
    `outPopThreshold`, `inAct.c` and `inActSqrt` now have
    internal effect parameter 1.
  * Using `outPopMore`, `outPopSqrtMore`, `outPopThreshold`, or `inAct.c`
    with an internal effect parameter less than 1 leads to an error.

## Functionality

  * New method `print.coDyadCovar`.
  * New method `print.varDyadCovar`.

## Bug corrections

  * Give a constant dyadic covariate, if constructed from a sparse matrix,
    also the `vardims` attribute.

# RSiena 1.6.12 (2026-09-15)

## Effects

  * Effect `toU` corrected.
  * New effect group `dyadFirstBipartiteObjective`.
  * Effects `toU` and `WXX` now also available for two-mode networks.
    Effect group `dyadANetNetObjective` is empty now.
    (Retained for possible later use.)
  * Change to `make_specification` to allow empty effect groups.

## Functionality

  * Changes in `interpret_size` making the result a list of objects,
    starting with one object for each dependent variable;
    and dropping `interpret_size.sienaEffects`, i.e. the possibility
    to run `interpret_size` without a `sienaFit` object.
  * `toggleProbabilities` are returned by `interpret_size` only if
    `getChangeStatistics` is `TRUE`.
  * Changed the class name of the object created by `interpret_size`
    from `sienaRI` to `siena_sizes`.
  * New method `print.siena_sizes` giving the significances/p-values
    of the separate estimated parameters, the semi-standardized parameters,
    and the degree of certainty.
  * New method `print.summary.siena_sizes` giving the standard
    deviations of the change statistics and the expected relative importance
    of the effects.
  * Better error messages for `make_data_rsiena` in the case of
    incorrect node sets for bipartite networks.
  * Component `initial_theta` added to `sienaFit` objects.

## Bug corrections

  * Effect `toU` corrected.
  * Adherence to positivity constraints during parameter updates in
    Phase 2 corrected for the `doubleAveraging=TRUE` option.
  * Correction of use of `splitDepVars` in `initializeFRAN`.
  * Changes in `CalculateDerivative` in `phase1.r`
    (in a part used only by `multi_siena` to handle estimation
    difficulties).
  * In `transformScript`, deleted the last `s` in `as_covariate_rsienas`.
  * Error message in `as_covariate_rsiena`
    for square dyadic covariates corrected.

## Documentation

  * Explanation of effect groups `dyadBipartiteObjective`,
    `dyadFirstBipartiteObjective`, and `dyadSecondBipartiteObjective`,
    involving a dyadic covariate and a dependent two-mode network, added
    to manual.

# RSiena 1.6.11 (2026-07-16)

## Effects


## Functionality

  * New auxiliary functions `AC_Moran` and `AC_Geary`.
  * In `transformScript`, the replacement for `sienaCompositionChangeFromFile`
    was put before the replacement for `sienaCompositionChange`.
  * The component `theta` of results of function `siena`, the result of
    functions `coef`, and `estimate_onestep` have got a class `coef_siena`,
    which has its own `print` method (to allow vertical printing).
  * Function `coef` now has default `shortenNames=FALSE`.
  * Alias `coefficients` for `coef`.
  * Remark to console about output file for `siena` only when
    `silent=FALSE`.

# RSiena 1.6.10 (2026-06-14)

## Functionality

  * Undo sorting of returned data frames for `returnChains=TRUE`
    (`siena07models.cpp`).

## Bug corrections

  * Running `siena` with `returnChains = TRUE, returnDataFrame = TRUE`
    corrected.

# RSiena 1.6.9 (2026-06-10)

## Functionality

  * `print.sienaGroup` now also specifies the node sets for covariates
    and restricts printed line lengths to 64.
  * Use of `r` in `estimate_onestep` effectuated.
  * `checkEffects.R` corrected so that it will run without errors
    and can be used for batch checking (will take a long time).

## Bug corrections

  * `make_specification` corrected for a continuous dependent behavior variable
    and for two dependent networks and varying actor covariates (`effects.r`).
  * Use of `prevAns` with one-step estimator corrected (`initializeFRAN.r`).

# RSiena 1.6.8 (2026-06-06)

## Effects

  * Selection of effects for combinations of two dependent networks
    and an actor covariate improved, which leads to including
    more effects for combinations where one of the dependent networks
    is bipartite (`effects.r`, `effectsDocumentation.r`).

## Functionality

  * New function `estimate_onestep`.
  * Option `onestep` for `update_theta.sienaEffects` changed.
  * Hidden option to use the one-step estimator with `prevAns` in `siena`
    (`initializeFRAN.r`).
  * `print.sienadata` now specifies the node sets for covariates
    and restricts printed line lengths to 64.
  * More informative error message in `make_data_rsiena` if the number
    of elements of the second node set for bipartite networks is not correct.
  * In `transformScript`, the replacement for `descriptives.sienaGOF`
    was put before the replacement for `sienaGOF`.
  * Error message in `effectsDocumentation` if the set of `effectGroups`
    included is incorrect (meaningful only for checking the package).

## Coding

  * Reorganization and clarification of `effectGroups` for combinations
    of two dependent networks and an actor covariate:
    these now are `covarNetNetObjective`, `covarAWNetNetObjective`,
    `covarADNetNetObjective`, `covarBNetNetObjective`, `covarBXNetNetObjective`
    (`effects.r`, `effectsDocumentation.r`).

# RSiena 1.6.7 (2026-05-15)

## Functionality

  * Option `onestep` for `test_parameter(..., method="score", ...)`.
  * Option `onestep` for `update_theta`.
  * Name `sienaNet` added to `transformScript` as one of the names
    to be replaced.
  * Small comment changes in `initializeFRAN.r` and `maxlikec.r`.
  * `make_effects` also works for `sienadata` objects older than 1.4.10
    (due to small change in `effects.r`).

# RSiena 1.6.6 (2026-04-20)

## Coding

  * Stack handling of `getChangeContributionsList' improved in
  `siena07utilities.cpp', for compliance with CRAN.

# RSiena 1.6.5 (2026-04-08)

## Coding

  * In help files for `interpret_influence', `interpret_selection',
  `make_specification', `set_effect', `test_gof_auxiliary', and `test_time',
  keyword handling corrected.
  * In help file for `interpret_size_dynamics', part of example code disabled
  for testing due to time exceeding 5 seconds.

# RSiena 1.6.4 (2026-04-07)

## Bug corrections

  * For `test_gof`,
    a bug in the handling of auxiliary functions was fixed.

# RSiena 1.6.3 (2026-03-23)

## Effects

  * New effects `outdegMixedPop` and `indegMixedPop`.
  * `endowment`=TRUE for `XWX1`, `XWX2`, and `cl.XWX1`.

## Functionality

  * Auxiliary function `egoAlterCovarComb` for `test_gof`.

  * Option `splitDepvars` for `set_algorithm_saom`.
  * The quasi-Newton Raphson update step at the end of Phase 1 used
    matrix `dinvv`, which is the partially diagonalized version of `dinv`.
    This now uses `dinvv`, unless `splitDepvars`=-1.
  * Column names `inter1` and `inter2` of the result of `effectsDocumentation`
    changed to `covar1` and `covar2`.
  * Better error message for `set_interaction` in case `shortNames`
    is not a list.
  * In `sienaTest` objects, if the test is one-dimensional, the standard error
    of the linear combination is given as an additional component `sterror`
    and included in `print.sienaTest`.
  * Mean structural dissimilarity values for balance calculations
    dropped from `write_report` (almost never used, therefore confusing).
  * Several checks for objects being of class 'siena' extended to
    alternatively being of class 'sienadata'.
  * `newparallel.R' extended by a test using `test_gof`.
  * `importFrom` used for package `network`.
  * " " and "." changed to "_" in `fromObjectToText` (names for `coef`
    and `vcov`) and `fromObjectToText` (in `siena_table`).

## Bug corrections

  * For `transformScript`, processing of `Multipar.RSiena` added.
  * For `test_gof`,
    all arguments are transferred to the call of `sienaGOF`.
  * For `interpret_selection`,
    all arguments are transferred to the call of `selectionTable`.
  * For `interpret_influence`,
    all arguments are transferred to the call of `influenceTable`.

## Documentation

  * Manual updated to new function names and use of `autograph` for
    plotting influence and selection tables.
  * In help file for `set_interaction`, treatment of `shortNames`
    corrected.
  * In help file for `set_effect`, treatment of `covar1` and `covar2`
    corrected.

## Coding

  * `Rf_PrintValue` in `Chain.cpp` dropped
    (was leftover from earlier debugging).
  * `Rf_findVar` replaced by `R_getVar` in `siena07models.cpp`
    in view of requirements of `R 4.5.3`; requires at least `R 4.5.0`.
  * Depends on R changed to `(>= 4.5.0)`.

# RSiena 1.6.2 (2026-02-26)

## Functionality

  * Function `transformScript`.

  * New method `write_report` for `sienadata` objects,
    replacing `print01Report` (which still is retained).

  * Attribute `EgoAlter` added to `sienaGOF` results,
    which is `TRUE` currently only for `egoAlterCombi`
    (the purpose is to use it for plotting).

## Coding

  * `returnDeps` mentioned explicitly as an argument for `siena`
    (and not just as an element of ...).
  * Some occurrences of deparse(substitute(.)) accompanied by
    a check and subsequent potential stop in case of
    objects resulting from piping.
  * `sienaAlgorithmCreate` modified for different operation
    in case it is called from `transformScript`.
  * 'parallel.R' in the `tests` directory is replaced by 'newparallel.R'
    which uses the new names and no `parallelTesting`.

# RSiena 1.6.1 (2026-01-20)

## Effects

  * Effects `sameXOutAct`, `diffXOutAct`, `crossXOutAct` also implemented
    for two-mode networks.
  * Parameter values 0 and -1 added for `outPop` and `inAct`
    (earlier these were wrongly mentioned here as `outAct` and `inPop`).

## Coding

  * <math.h> replaced by <cmath> in C++ code.

# RSiena 1.6.0 (2026-01-04)

## Functionality

  * Overhaul of naming system, which required many new function and methods.

  * Warning if `egoAlterCombi` is used with more than 99 ego-alter values.

## Bug corrections

  * `checkImpossibleChanges` restricted to networks.
  * `checkZeroChanges` adapted to also cover behavioral variables.

## Documentation

  * Chapter 3 was inserted in the manual to explain the new function names.
    Appendix A, "List of Functions in Order of Execution", was dropped
    and the author of this appendix, Paulina Preciado Lopez, was
    accordingly dropped from the list of authors of the manual.
    Greetings, Paulina!}
  * Example of `dyadicCov` for ego-alter combinations dropped,
    as this is already covered by `egoAlterCombi`.

# RSiena 1.5.7 (2025-11-03)

## Effects

  * Completely refactored diffusion rate effects as a child of newly
    constructed abstract class behaviorRateEffect that is used in
    StatisticCalculator and DependentVariable for calculation of rates, scores
    and statistics. New diffusion rate effects can now be added relatively
    easily with a new cpp file. Closes #97 .
  * NetworkDependentBehaviorEffects can now also use twopath tables.
    Also added a two-path-count helper function.
  * New distance 2 exposure diffusion rate effects `totInExposureDist2`,
   `totAInExposureDist2`, `anyInExposureDist2`, behavior effects `totPopAlt`,
   `totGroup`, `indegAvGroup`, `indegtotGroup`, `totGwdspFFAlt`, `totGwdspFBAlt_nc`
   and new behavior effects without centering `quad_nc`,
   `avInAltDist2_nc`, `totInAltDist2_nc`, `avTinaltDist2_nc`, `totAInAltDist2_nc`,
   `totGwdspFFAlt_nc`, `totGwdspFBAlt_nc`.
 * New effects `avSameXAlt`, `totSameXAlt`, `avSameXInAlt`, `totSameXInalt`,
   `avXRecAlt`, totXRecAlt`, `avSameXRecAlt`, `totSameXRecAlt`,
   `avAltSameX`, `totAltSameX`, `avRecAltSameX`, `totRecAltSameX`.
  * New effects `avInAltAltX`, `totInAltAltX`, `avRecAltAltX`, `totRecAltAltX`,
    `avAltSameX`, `totAltSameX`, `avInAltSameX`, `totInAltSameX`,
    `avRecAltSameX`, `totRecAltSameX`.

## Documentation

  * A new subsection was added to `Siena_algorithms` to explain the new
    construction of diffusion rate effects.

## Coding

  * Slightly refactored contribution, target and actortarget getter to use
  a unified API for setting up C++ objects.
  * Corrected how static contributions are extracted to actually calculate
    correct contributions for the first potential ministep in each period,
    using the values at the start of the period to calculate allowed changes and
    effect change statistics. This means that there is no calculation of the
    first ministep after the last observation wave anymore. This also means that
    sienaRI does not calculate a RI measure at the last observation moment.
    Added clarification in and cleaned up the documentation and scripts
    for `siena07`, `sienaRI`, and `sienaRIDynamics`.
  * Eliminated additional test file for chains and integrated into `parallel.R`
    as far as it seemed necessary.
  * Cleaned up some legacy code related to rate effects.
  * Reprogrammed effects `avXAlt`, `totXAlt`, `avXInAlt`, `totXInalt`
    for greater efficiency (class `AltersCovariateAverageEffect`).
    Removed class `InAltersCovariateAverageEffect`.
  * Dropped `EpochSimulation::updateParameters`,
    `DependentVariable::updateBasicRate`,
    `DependentVariable::updateEffectParameters`. These were not used at all.
  * Dropped algorithm as an argument for function `unpackData` and
    `getChangeContributions`, and as a consequence also from
    `getTheActorStatistics` and argument `x` from `actorTargets`.

# RSiena 1.5.6 (2025-10-28)

## Functionality

  * Auxiliary function `egoAlterCombi` for GoF now omits values
    where the behavioral variable is `NA`.
  * Various small additions to output of `siena07` for `verbose=TRUE`
    (`phase1.r` and `phase2.r`).

## Coding

  * The virtual function `preprocessEgo` now is defined properly for
    the function classes `NetworkAlterFunction`,
   `CovariateNetworkAlterFunction`, `DoubleCovariateFunction`,
   `SameCovariateInTiesFunction`.
   This was done to correct a bug that appeared for effect `sameXInPop`
   for a two-mode network; perhaps there was a similar bug for `diffXInPop`,
   `sameXOutAct`, `diffXOutAct`, and `sameXVInPop`.

# RSiena 1.5.5

## Functionality

  * Auxiliary function `egoAlterCombi` for GoF now omits values
    where the behavioral variable is `NA`.
  * Various small additions to output of `siena07` for `verbose=TRUE`
    (`phase1.r` and `phase2.r`).

## Coding

  * The virtual function `preprocessEgo` now is defined properly for
    the function classes `NetworkAlterFunction`,
   `CovariateNetworkAlterFunction`, `DoubleCovariateFunction`,
   `SameCovariateInTiesFunction`.
   This was done to correct a bug that appeared for effect `sameXInPop`
   for a two-mode network; perhaps there was a similar bug for `diffXInPop`,
   `sameXOutAct`, `diffXOutAct`, and `sameXVInPop`.

# RSiena 1.5.3 (2025-10-17)

## Effects

  * New effects `quad_cc`, `avAlt_cc`, `totAlt_cc`.

# RSiena 1.5.2 (2025-09-06)

## Effects

  * New effects `outActMore_ego`, `outActSqrtMore_ego`, `outMore_ego`,
    `outPopMore`, `outPopSqrtMore`, `outPopThreshold`.

## Functionality

  * `selectionTable` got an attribute `quad` indicating whether the plot
    is a quadratic function.
  * Users can now extract now extract the changeContributions when running
    `siena07` by setting an argument `returnChangeContributions=TRUE`.
    If used together with `nsub=0` and `prevAns` or modified initial
    values in the effects object, especially useful for post-estimation,
    e.g. in `sienaRIDynamics`.
  * `sienaRIDynamics` uses siena07 directly now and is reinstated.

## Coding

  * Use `(any(!gmm))` in  `initializeFRAN` to allow the use of a `prevAns`
    object with a different estimation method for a multigroup estimation.

# RSiena 1.5.1 (2025-07-12)

## Effects

  * New effects `divOut_ego`, `divIn_ego`.

## Functionality

  * `sienaRI` reinstated.
  * Option `prML=2` for maximum likelihood estimation
    using the `move` proposal step reinstated (`sienaAlgorithmCreate`).

## Coding

  * Imported functions from packages `Matrix`, `lattice`, `parallel`, `MASS`,
    and `xtable` mentioned specifically in the `Namespace`
    instead of importing these entire packages.

# RSiena 1.5.0 (2025-07-05)

*New CRAN version.*

## Package

  * Christian Steglich now is maintainer.

# RSiena 1.4.25 (2025-07-05)

## Coding

  * Undid other changes in version 1.4.23 to
    `getTargetsChangeContributions` in `siena07setup.cpp`.

# RSiena 1.4.24 (2025-07-04)

## Effects

  * Error for creating effects in effects group `dyadSecondBipartiteObjective`
    was corrected in file `effects.r`,
    so they now are included also for changing dyadic covariates.
    This affected effects `XWX`, `XWX1`, and `XWX2`.

## Coding

  * Function `Chains:printConsecutiveCancelingPairs` deleted from `model\ml`,
    because it was not used and led to a protection error.
  * Undid changes in version 1.4.23 to `getTargetActorStatistics` and
    `getTargetsChangeContributions` in `siena07setup.cpp`.

# RSiena 1.4.23 (2025-05-03)

## Effects

  * New effects `fromAny`, `sameInXCycle4`.
  * Effect shortName `cycle4ND` replaced by `cycle4`.
  * Better treatment of missing covariate values in effect `sameXCycle4`.
  * Internal effect parameter values 3 and 4 for `sameXInPop`,`diffXInPop`,
    `sameXInPopIntn`,  `sameXInActIntn`, `homXOutAct2`.
  * New C++ class `CatCovariateDependentNetworkEffect` (for `homXOutAct2`).
  * Added `(#)` to the `effectName` of `from`, `sameXInPop`, `diffXInPop`,
	`sameXVInPop`, `sameXVInPop2`.

## Functionality

  * In `print.sienaEffects(..., includeShortNames=TRUE)`, the `effectNumber`
    is also printed.

## Bug corrections

  * Repaired (hopefully) memory leak in `getTargetActorStatistics` and
    `getTargetsChangeContributions` in `siena07setup.cpp`.
  * Repaired (hopefully) memory leak in `move` in `MLSimulation.cpp`.
  * Repaired memory leak  in `DoubleCovariateCatFunction`.

## Documentation

  * Definition of effects `outRateLog`, `inRateLog`, and `recipRateLog`
    corrected in the manual.

## Coding

  * Class `Covariate` has new variable `covariateN`, which then is transferred
    as `covarN` to `CovariateDependentNetworkEffect` and
    `DoubleCovariateFunction`.

# RSiena 1.4.22 (2025-02-08)

## Effects

  * Internal parameter 0 (for log(x)) added for `outActIntn`.
    (It would be trivial to implement this also for the other
    mixed degree effects, but currently there seems no need.)

## Functionality

  * New auxiliary GOF function `egoAlterCombi`.
  * Parameter `showAll` added to `plot.sienaGOF`.

  * New table `IntLogTable` and new generic function`IntLogFunction`.

## Bug corrections

  * In `sienaGOF`,  if the auxiliaryFunction does not always
    give vectors of the same length, the error message gives properly
    the name of the auxiliaryFunction.

# RSiena 1.4.21 (2024-12-18)

## Effects

  * New effect `altHigherEgoX`.
  * Effect `higher` also implemented for symmetric networks.
  * Used # in name of threshold effects.

## Functionality

  * New functions `selectionTable` and `influenceTable`,
    with `print` methods.

## Bug corrections

  * In `siena.table`,  fixed parameter values are not reported as NA,
    but as their fixed values.

## Messages

  * If `includeInteraction` is called with argument `parameter`,
    an error message appears that this keyword should not be given.
  * Extension of message in `sienaTimeTest` given in the case of
    collinearities.

## Documentation

  * Improved explanation of the use of `interaction1` and `interaction2`
    in the help page for `includeInteraction`.

# RSiena 1.4.20 (2024-11-10)

## Effects

  * New effects `varAlt` and `avSimVarAlt`.

## Bug corrections

  * Interaction effects for continuous behavior now turned off. The R side of
    `includeInteraction` for continuous behavior had been implemented but
    not the C++ side, so now an error message is given.

## Messages

  * If `includeInteraction' is called for a continuous behavior effect, an
    error message is given that interaction effects are not yet implemented
    for continuous behavior.

## Coding

  * For the new effects, `lvariance`, the behavior variance over all but the
    last wave, was included as member data of `BehaviorLongitudinalData`
    together with the corresponding member functions.

# RSiena 1.4.19 (2024-09-03)

## Effects

  * New effects `outThreshold` and `outThreshold2`.
  * `outActIntn` is an ego effect (`allEffects.csv`).

## Functionality

  * Network option 11 = `NETCONTEMP` for use of contemporaneous statistics
    for estimating all evaluation effects of the network variable.

## Bug corrections

  * Error corrected that occurred for estimation by the GMoM if
    some effects are fixed.
  * List of effect names when `thetaBound` is exceeded corrected (`phase2.r`).

## Messages

  * If `setEffect` is called for an effect with `type=gmm`, an error message
    is given that the function called should be `includeGMoMStatistics`.

# RSiena 1.4.18 (2024-07-31)

## Effects

  * New gmm effects for co-evolution of multiple networks:
    `crprod_gmm`, `to_gmm`, `from_gmm`.

## Bug corrections

  * Bug corrected in `sienaGOF` which occurred for models with tested effects
    if `iterations` is less than `sienaFitObject$n3`.

## Coding

  * The new gmm effects required the extension of the function classes
    `AlterFunction`, `NetworkAlterFunction`, and `MixedNetworkAlterFunction`
    to allow making estimation statistics depend totally on the simulated state.
  * Function `fixUpEffectNames(effects, defaultEffects)`
    moved from `initializeFRAN.r` to `sienaEffects.r`.

# RSiena 1.4.13 (2024-06-06)

## Effects

  * New effect `homXOutAct2`.

## Functionality

  * The handling of internal effect parameters in the columns `effectName`
    and `functionName` of `sienaEffects` objects is improved.
    This was achieved by changes in functions `setEffect`
    and `includeInteraction`.
    Effectnames as reproduced by `sienaFit` objects should now contain the
    correct values of internal effect parameters.
  * New parameter `thetaBound` for `siena07`, which has the effect of stopping
    the estimation process if some parameters become too large (which would
    signal divergence).
  * Display of deviations in `siena07gui` modified so that numbers larger
    than or equal to 1e5 in absolute value are displayed in exponential format
    (and use only one line in the gui) (function `FormatString` in `siena07.r`).

## Bug corrections

  * Function `setEffect` corrected (it did not give the proper internal
    parameters in the `effectName`).
  * Function `updateSpecification` corrected (it did not work properly
    for including interactions).

# RSiena 1.4.12 (2024-04-27)

## Coding

  * All objects created by functions, if not print or summary,
   now have an attribute "version", which is the package version.

## Package

  * New RSiena logo inst/rsienalogo-2.png

# RSiena 1.4.11 (2024-04-23)

## Effects

  * Effect name `outOutDist2AvIntn` changed to `avAlt.2M.tot`.
  * New effects `avAlt.2M.tie`, `avAlt.2M.tot`, `avAltU.2M.tie`,
    `dist2OutInActIntn`, `nDist2ActIntn`, `sharedToU`.
  * Changed sqrt treatment in `outOutDist2ActIntn` and
    `outOutDist2AvIntn` / `avAlt.2M.tot`.

## Functionality

  * Method `print.sienaEffects` has an extra parameter `includeShortNames`
    to do what the name of this parameter suggests.
  * Improved error message for function `updateSpecification`.

# RSiena 1.4.10 (2024-03-25)

## Effects

  * Effects `sameXV` and `sameXVInPop` added for symmetric networks,
    and restricted to integer-valued variables in the range from 0 to 20.

## Functionality

  * Parameter `silent` (new in version 1.4.8)
    in `sienaAlgorithmCreate` activated.

## Coding

  * Actor covariates in `sienaData` have a new attribute `lowIntegers`
    used for in/excluding effects `sameXVInPop` and `sameXV` in
    `getEffects`.

# RSiena 1.4.9 (2024-03-21)

## Effects

  * New effects `crossXOutAct`, `outOutDist2ActIntn`,
    `outOutDist2AvIntn`, `inPopOutW`.
  * New effect group `doubleCovarNetObjective`.
  * New effects `sameXV` and `sameXVInPop` for bipartite networks.
  * `sameXCycle4` added for one-mode and symmetric networks.
  * `sharedTo` gets default internal effect parameter `p=3`.

## Functionality

  * Function `updateSpecification` now also updates interaction effects
    and `initialValues`.

## Coding

  * Internal functions `numberIntn`, `numberBehIntn`, `checkVersion`
    defined in file `initializeFRAN.r`.
  * The `Covariate` class and its descendants (all actor covariates)
    now have functions `min` and `max`.

# RSiena 1.4.8 (2024-02-29)

## Functionality

  * New parameter `silent` in `sienaAlgorithmCreate`.

## Bug corrections

  * Correction of memory leak in `siena07setup.ccp` for ML estimation.

# RSiena 1.4.7 (2024-02-21)

*New CRAN version.*

## Bug corrections

  * Correction (again) of error message in `siena07utilities::Rterminate`.

# RSiena 1.4.6 (2024-02-19)

## Functionality

  * New parameter `targets` in `siena07`, used to supersede the targets
    calculated from the data (not for use in estimation for regular data sets,
    see the help file for `siena07`).
  * `effectsDocumentation` reports to the console
    the name of the file that was written.
  * `sienaDataCreate` stops with an error message if there is a bipartite
    network before a one-mode network.
  * If the data contains a continuous dependent behavioral variable and
    the algorithm specifies conditional estimation, the estimation stops
    with a clear error message.

  * `sienaRI` temporarily disabled because of a memory leak.
  * The option `prML=2` temporarily disabled because of a memory leak in the
    `move` proposal distribution (`sienaAlgorithmCreate`).
  * `doMoreUpdates` moved from `maxlike.r` to `maxlikecalc.r`.
    The rest of `maxlike.r` as well as `maxlikefn.Rd` deleted.
    These were not used anywhere.

## Bug corrections

  * R_NO_REMAP included, and "\Rf_" prepended to all function names used
    from `Rinternals.h` and `R_ext/Error.h` (in `siena07models.cpp`,
    `siena07utilities.cpp`, `siena07setup.cpp` and `siena07internals.cpp`)
    and various other places
    (in accordance with "Writing R Extensions").
  * Corrected wrong length of `lprobabilityArray` in `MLSimulation.h`,
    and cleaned up a bit.
  * In `MLSimulation.cpp`, various sets of "delete" commands reordered so as
    to be in opposite order of the corresponding "new" commands.
  * Correction of error message in `BehaviorVariable::accumulateDerivatives`
    and in `siena07utilities::Rterminate`.
  * Allow `sienaDataCreate` to work with a single variable defined as
    a dependent network given as a list of sparse matrices.
  * Allow `getEffects` to construct effects of more than one dependent network
    on continuous behavior dependent variables.
  * Added some "drop=FALSE" in `initializeFRAN.r` to guard against
    dimension loss in the construction of sparse matrices.
  * Change check for constant dyadic covariates for sparse matrices (issue #88).
  * Some of the recently added effect groups were missing from
    `effectsDocumentation`. This led to an incomplete listing of the effects.
    They are now included.

## Package

  * List of changes in the code before 2022 moved from `NEWS.md` to `ONEWS_gh`.

# RSiena 1.4.5 (2024-02-14)

## Bug corrections

  * Put `#include <Rinternals.h>` as the last of the include commands
    in various `.cpp` files (Tomas Kalibera).

## Package

  * Migrated package repository to "stocnet" organisation.

# RSiena 1.4.2 (2023-12-14)

## Effects

  * New effects `outXMore`, `outMore3`.
  * `Interactiontype` of `altLThresholdX` and `altRThresholdX` is dyadic.
  * `Interactiontype` of `degAbsDiffX`, `degPosDiffX`, and `degNegDiffX`
    is "" (blank).
  * Corrected effect `outMore`.

## Functionality

  * New parameter `iterations` in `sienaGOF` to allow shorter computations.

## Coding

  * `bxeffects` initialized to 0 in `ContinuousVariable::accumulateScores`.
  * All private variable declarations in the C++ `*.h` files
    were initialized using braces.
  * In `mixedTriadCensus`, the check of the condition about the matrix
    dimensions was split into its two parts.
  * `TruncatedOutdegreeEffect2` dropped from `src/model/effects`
    (was superfluous).

# RSiena 1.4.1 (2023-11-01)

*New CRAN version.*

## Documentation

  * Changes in accordance with "Guidelines for Rd files".

# RSiena 1.4.0 (2023-10-31)

## Coding

  * Superfluous "lsimulatedDistance" in `SdeSimulation.h` deleted.
  * In `PrimarySettingEffect.cpp`, used `to_string` for converting a number
    to string in an error message.

## Package

  * `Author` field omitted in `DESCRIPTION`, because `Author@R` is sufficient.

  * Superfluous files in `inst` directory omitted.
  * New `CITATION`.

# RSiena 1.3.28 (2023-10-11)

## Effects

  * `threshold`, `threshold2`, `threshold3`, `threshold4` changed to
    work with non-centered parameters (not backward-compatible).

## Documentation

  * Descriptions of effects `altInDist2W` and `totInDist2W` added
    to the manual (the effects had been there since a long time,
    but not documented).

# RSiena 1.3.27 (2023-09-29)

## Effects

  * `avInSimDist2`, `totInSimDist2`, `sameEgoDist2`,`sameEgoInDist2`,
    `outMore2`, `divOutEgoIntn`, `divInEgoIntn`, `divOutAltIntn`,
    `divInAltIntn`.
  * `avTAltDist2` and `totTAltDist2` also implemented for behavior co-evolving
    with symmetric networks.

## Documentation

  * Some explanation is given in the manual about internal effect parameters
    for interactions created by `includeInteraction`.

## Coding

  * Corrected one line in `siena07models.cpp`, which led to slowness of
    `siena07` since version 1.3.18.

# RSiena 1.3.26 (2023-08-15)

## Bug corrections

  * Period/groupwise tests in `sienaTimeTest` corrected for the case of
    non-saturated sets of dummy variables.
  * `plot.sienaTimeTest` for "pairwise=TRUE" changed so that the warning
    is avoided.
  * `sienaGOF` corrected so that again it can handle auxiliary functions
    referring to more than one `varName` (such as in `mixedTriadCensus`).

## Coding

  * Improved Phase 1 derivative matrix computation for basic SDE parameters.
  * Added continuous behavior to returned simulated data.

# RSiena 1.3.24 (2023-08-01)

## Bug corrections

  * In `getEffects`, the effects object was given an attribute `version`,
    which was not done correctly in version 1.3.23.
    (This led to always giving a warning if any interaction effects were
    specified.)
  * Corrections of implementation of acceptance by `sienaGOF` of a list of
    `sienaFit` objects (was not correct in version 1.3.23).

## Tests

  * function `includeInteraction` used in "parallel.R" (for testing).

# RSiena 1.3.23 (2023-06-29)

## Effects

  * New effects `diffWXClosure`, `sameWWClosure`,  `diffWWClosure`,
    `diffXWClosure`, `sameXWClosure`, `unequalX`.
  * `JoutMix` made available for bipartite dependent networks.
  * For continuous behavior variables depending on a bipartite dependent
    network, the effect group `continuousBipartiteObjective` was created,
    with effects `outdeg`, `outdegSqrt`, and `isolateOut`.
  * `sameXOutAct` and `diffXOutAct` now have a parameter 2 for `sqrt`.

## Functionality

  * The model for continuous behavior variables seems to work now,
    because of the first correction mentioned above.
  * `sienaGOF` now also accepts a list of `sienaFit` objects.

## Bug corrections

  * In `initializeFRAN`, the call of `getEffects` now is dependent on
    the value of attribute "onePeriodSde".
  * The error was corrected that occurred if `useStdInits = TRUE`
    in `sienaAlgorithmCreate` and the effects object includes
    interaction effects.
  * In `sienaDataCreate`, the warning message that there is at least one
    `upOnly` period now is made for each dependent variable instead of
    only the last.
  * In `getEffects`, the effects object was given an attribute `onePeriodSde`
    and an attribute `version`.
  * In `initializeFRAN`, the comparison between `effects` and
    `defaultEffects` now is based on `shortName` instead of `effectName`
    (`effectName` was changed if there are interaction effects),
    excluding the lines in the effects object for `unspInt` and `behUnspInt`
    to allow effects objects created
    with non-default values of `nintn` and `behNintn`.

## Coding

  * Better text for stop in `initializeFRAN` when there is a mismatch
    between effects objects disabling the creation of interaction effects.
  * Warning in `initializeFRAN` if the version of the effects object
    is not current and the effects object contains interaction effects
    (then it is possible that the interacting effects are chosen incorrectly,
    even though the `effectName` of the interaction seems OK).
  * Better error message in `sienaGOF` if `groupName` or `varName` is incorrect.
  * Use default bandwidth selection in violin plot for `sienaGOF`
    (the use of "nrd" sometimes led to absent plots because of negative bw).

# RSiena 1.3.22 (2023-05-11)

## Functionality

  * For one-mode networks, new model options `DOUBLESTEP25`, `DOUBLESTEP50`,
    `DOUBLESTEP75`, `DOUBLESTEP100`.

## Bug corrections

  * The first item in "Coding" implies correction of several distance-2 network
	 effects such as `altDist2`, `totDist2` and `altInDist2`.
  * In `sienaAlgorithmCreate`, changed default `prML=2` back to `prML=1`;
    stop if Maximum Likelihood estimation is attempted for a data set
    containing more than one dependent variable
    with `prML=2` (implemented in `initializeFRAN.r`).

## Coding

  * Corrected and cleaned up virtual definitions in `AlterFunction` and its
    descendants, in particular `CovariateNetworkAlterFunction`.
  * Added `const` to virtual specification of `value` in `AlterFunction.h`
    and all of its descendants.
  * Replaced ambiguous call to `std::abs` in `AbsDiffFunction.cpp`.

# RSiena 1.3.20 (2023-04-22)

## Functionality

  * The keyword `parameter` in `includeInteraction` was dropped because it did
    not have any consequences. The help page for `includeInteraction` now
    explains how internal effect parameters for user-defined interactions
    are determined.
  * The column `dimnames` of the `Simulations` array returned by `sienaGOF`
    are set to the names of the elements of the auxiliary function.
  * Standard deviations added to output of `descriptives.sienaGOF`.
  * Improved error message in `initializeFRAN` in the case of mismatch between
    effects objects.
  * Warning in `sienaAlgorithmCreate` if `(maxlike && (!is.null(MaxDegree)))`.
    This is now also mentioned in the help page for `sienaAlgorithmCreate`.

## Bug corrections

  * `updateSpecification` (in `effectsMethods`) now also updates
    internal parameter values.
  * In `TriadCensus`, the empty network will not lead to an error
    but be reported with the correct triad census.
  * For `reciAct`, check whether internal parameter ==2 replaced by check
    whether absolute difference from 2 is less than 0.001.
  * In `phase2.r`, `z$sd` is calculated using `sqrt(pmax(..., 0))` to avoid the
    extremely rare case of a negative calculated variance.
  * In `sienaDataCreate`, handling of structurally determined values
    in `checkConstraints` corrected (thanks to issue raised by Jos Elkink).

## Documentation

  * Reference about score-type test added to `Wald.Rd`.
  * In the help page for `sienaDependent`, it is mentioned that if there are
    one-mode as well as two-mode dependent networks,
    the one-mode networks should come first.

# RSiena 1.3.19 (2023-02-07)

## Effects

  * New effect `inPop_dya`.
  * Parameter 2 for `sameXInPop` and `diffXInPop`.

## Functionality

  * `coCovar` and `varCovar` now can handle variables with only one
    non-missing value, but will stop with an error message
    if all values are missing.

## Bug corrections

  * Help page for `siena07` corrected with respect to `x$lessMem`.

## Coding

  * `siena07internals.cpp` adapted to be compatible with new clang 16 C++
    compiler (thanks to Brian Ripley).

# RSiena 1.3.18 (2023-01-29)

## Functionality

  * Additional step type `move` for MH proposal distribution
    for likelihood estimation (thanks to Charlotte Greenan).
  * Accordingly, parameters changed that are used in `sienaAlgorithmCreate`
   for probabilities of MH steps, now summarized in `prML`; with a new default.
  * List elements `accepts`, `rejects`, `aborts` for `sienaFit` objects
    produced by ML estimation improved/corrected by reorganizing them in C++.
  * List element `ac3` added to `sienaFit` object if `maxlike`.

# RSiena 1.3.17 (2023-01-06)

## Functionality

  * `sienaGOF` now accepts simulated auxiliary statistics containing missing
    values. If there are any, this will be reported with a warning
    if `giveNAWarning` is `TRUE`.
  * `sienaDataCreate` now also accepts, as "...", a list of such objects.

# RSiena 1.3.16 (2023-01-02)

## Effects

    `inPopIntnX`, `inActIntnX`, `outPopIntnX`, `outActIntnX`, `sameXInPopIntn`,
    `sameXOutPopIntn`, `sameXInActIntn`, `sameXOutActIntn` restored
    (these had got lost in some way...).

## Bug corrections


## Coding

  * All occurrences of `http` in `R` and `Rd` files changed to `https`.
  * `seq_len` used and superfluous `c()` omitted in various R files.

# RSiena 1.3.15 (2022-11-27)

## Bug corrections

  * `siena08`: correct p-value `pTsq` for overall test statistic `Tsq`
  * `print.summary.sienaMeta`, `siena07`, `print01Report`: drop RForge revision.
  * Correct "objname" to "projname" in `meta.table` (`siena08.r`).
  * Simplify `LaTeX` output of `meta.table`.
  * `seq_along` and `seq_len` used in `print01Report`.

# RSiena 1.3.14 (2022-11-04)

*New CRAN version.*

## Bug corrections

  * Update `configure` and  `configure.ac` (with help from Brian Ripley).

# RSiena 1.3.13 (2022-10-07)

## Coding

  * Replacements in EffectFactory.cpp of single | operator by ||.

# RSiena 1.3.12 (2022-10-06)

## Effects

  * Several new effects related to primary setting:
    `nonPCompress`, `primCompress`, `primary`, `primDegAct`,
    `primDegActDiff`, `primDegActDiffSqrt`, `primDegActSqrt`,
    `primDegActLog`, `primDegActInv`.
  * `gwdspFB` effect added for two-mode networks.
  * New effects `outAct_ego`, `inAct_ego`,`reciAct_ego`, `toAny`.
  * For effects `to`, `toBack`, `toRecip`, `mixedInXW`,
    internal effect parameter 3 now specifies truncation of the number of
    twosteps (change to `MixedTwoStepFunction`).

## Bug corrections

  * `universalOffset` initialized as 0; it was earlier initialized as
    the maximum real number (`NetworkLongitudinalData.cpp`).
  * `thetaStore` deleted (was trash in `phase2.r`).
  * Various comparisons for vectors with 0 changed to using `all`
    to avoid warnings (`initializeFRAN.r`).

## Documentation

  * Modified help page for `sienaRI`.
  * Small modifications of help page for `sienaGOF`.

## Coding

  * Changes to comply with new version of `Matrix` package.
  * Replacements in some C++ functions of single & and | operators by && and ||.

  * `sigmas` and `meansigmas` added to `sienaRI` object.
  * Print of standard deviations in the `sienaRI` object for `printSigma=TRUE`
    changed to using averages at the variance level.
  * If `returnThetas` in the call of `siena07`, also simulated estimation
    statistics during Phase 2 (deviations from targets) are returned.

# RSiena 1.3.11 (2022-05-30)

## Functionality

  * Further explanation of `mixedTriadCensus` in the help page for
    `sienaGOF-auxiliary`.

## Bug corrections

  * Correction in `effects.r` of error that led to warning
    for multivariate networks.
  * Correction of help page for `sienaGOF` (`groupName`).
  * Correction of `igraphNetworkExtraction` in the help page for
    `sienaGOF-auxiliary`.

# RSiena 1.3.10 (2022-04-28)

## Effects

  * New effects `avInAltW`, `avWInAlt`, `totInAltW`, `totWInAlt`
    (with help from Robert Krause).
  * Corrected implementation of `sharedTo`.

## Bug corrections

  * Bug corrected that occurred when several two-mode networks were included
    in the dependent variables, with an order restriction between them.
    (Correction of `HigherFilter` and `DisjointFilter`).

## Coding

  * Several modifications to enable traceback of errors occurring
    in checkSenderRange called in inTies.

# RSiena 1.3.9 (2022-03-18)

## Effects

  * Corrected implementation of `simAllNear` and `simAllFar`.

## Bug corrections

  * small correction of `summary.sienaGOF`.
  * small correction of `sienaTimeTest`.

# RSiena 1.3.8 (2022-03-07)

## Effects

  * Changed default internal effect parameter for `simAllNear` to 2 and for
    `simAllFar` to 4.

## Functionality

  * In `sienaTimeTest`, added `warn=FALSE` to `varCovar()` to avoid warnings.
  * Small improvements to help pages for `sienaGroupCreate` and `sienaGOF`.

## Bug corrections

  * corrected sienaRI for behavioral variables.
    This required changes in
    `StatisticCalculator::calculateBehaviorStatistics` and
    `StatisticCalculator::calculateBehaviorGMMStatistics`.
  * dropped exclusion of bipartite for sienaRI (only continuous excluded),
    but only if there are fewer second-mode nodes than actors.
    This required changes in
    `StatisticCalculator::calculateNetworkEvaluationStatistics`
    and in `siena07internals::getChangeContributionStatistics'.

# RSiena 1.3.7 (2022-02-18)

## Effects

  * New effect `avDeg`.

# RSiena 1.3.6 (2022-02-16)

## Effects

  * New effects  `simAllNear`,`simAllFar`, `absOutDiffIntn`, `avDegIntn`.
  * New effects `recipRateInv`, `recipRateLog` (Steffen Triebel).
  * Default internal effect parameter for `outOutActIntn`, `outOutAvIntn`,
    and `both` changed from 2 to 1.

## Functionality

   * Function `includeInteraction` now also can modify the `initialValue`
     of an effect; and the order of parameters for this function was changed,
     bringing it in line with `setEffect`.
   * Small clarifications of help pages for `includeInteraction` and
     `setEffect`.

# RSiena 1.3.5 and before

## Earlier changes

* See file `ONEWS_gf` in the source code at GitHub for changes
  in versions 1.2-26 to 1.3.5.

# RSiena 1.2-25 and before

## Earlier changes

* See file `ONEWS` in the source code at GitHub for changes
  in versions 17 to 1.2-25 (when the code was hosted at `R-forge`).
