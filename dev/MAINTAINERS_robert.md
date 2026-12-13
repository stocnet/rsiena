# Notes for the RSiena maintainers (branch `robert`, December 2026)

These are the points from the review of branch `robert` that need a decision
of the maintainers: questions about the model, effect definitions that do not
agree with the manual, and TODO notes in the code that I could not resolve
without knowing what was intended. Everything that could be fixed without
such a decision is fixed in the branch (see `NEWS.md` and
`dev/CHANGES_robert.md`).

Corrections of effects that change results are kept apart: branch `robert`
(version 1.7.0) does not have them; branch `1.7.2` is 1.7.0 plus one commit
with these corrections, their tests and their NEWS entries, so that they can
be checked separately.

Each point gives where it is (file and line in branch `robert` as of
10 December 2026), the exact text of the note if there is one, what the code
does, what I found and how I checked it, and a suggestion. "Checked" means run
against the package built from this branch; the R code to repeat the main
checks is in section 5.

## Overview

| # | Topic | Kind | Changes estimates? |
|---|---|---|---|
| 1.1 | `outAct.c` endowment statistic cut to an integer | **bug, fixed** in branch 1.7.2 | yes, for this effect |
| 1.2 | `degAbsDiffX`, `degPosDiffX`, `degNegDiffX` offered as endowment effects, refused by C++ | **bug** (effects table) | no; `siena()` stops |
| 1.3 | `cycle4`: description, manual formula and C++ describe three different statistics | definition | no; the meaning of the parameter |
| 1.4 | `cycle4` endowment statistic divided by 4 (TODO 22) | definition | no |
| 1.5 | `transTies` for non-directed networks not divided by 2 (TODO 23) | definition | no |
| 1.6 | Actor statistics of endowment effects differ from the targets | internal functions | no |
| 1.7 | `XRecip`: two identical branches (now one; the question remains) | code clarity | no |
| 1.8 | `totGwdspFFAlt`, `totGwdspFBAlt`: two identical branches | **done** | no |
| 2.1 | TODO 14: change contributions for `interpret_size()` ignore restrictions | feature | `interpret_size()` |
| 2.2 | TODO 15: no change contributions for endowment and creation effects | feature | no |
| 2.3 | TODO 16: no derivatives for symmetric model types 4 to 6 in ML | **ML diverges** | yes |
| 2.4 | TODO 17: settings steps with only "no change" | settings model | possibly |
| 2.5 | TODO 18: which settings add to the rate; rate score of settings | settings model | possibly (standard errors) |
| 2.6 | TODO 19: rates that depend on behavior | **already done**; note out of date | no |
| 2.7 | TODO 20: "set leavers back" in parallel mode | probably already done | no |
| 2.8 | TODO 21: missing and structural ties in the setting network | settings model | possibly |
| 3 | Settings models: state of the code | information | |
| 4 | Files written into the working directory (CRAN policy) | policy | no |
| 7 | Commented-out R code (531 lines): can it be removed? | question | no |
| 6.1 | ML move step (`prML = 2`) with a behavior variable crashed R | **bug, fixed** (conservatively); question on the intent | no (it crashed) |
| 13.1 | Setting size effects: statistic and contribution disagree | definition (`settingSizeActInv` fixed in 1.7.2) | yes, for these effects |
| 13.2 | Two-mode networks, fewer than two permitted alters: probabilities sum above 1 | question | possibly |
| 13.3 | `primarySetting()`, two-mode branches of `PrimaryLayer` | dead code | no |
| 13.4 | `HigherFilter`: the symmetric case looks reversed (only reachable through `make_constraint()` on a mixed pair) | question | only then |
| 13.5 | Small points: basic rate score divides by 0 with settings (unused); `susceptCovar` name in `DependentVariable` | information | no |
| 13.6 | Generic alter functions in the simulated state (GMoM): support everywhere or refuse? | question | no (no GMoM effect uses them) |
| 13.7 | `IntAlterFunction::intValue` never called | dead code | no |
| 13.8 | `homXTransTrip` mixed version does not check the ego for a missing value | question | possibly, with missing data || 14.1 | New effect `constraint_alter0`: change statistic is not the difference of its statistic | new effect question | for this effect |
| 14.2 | New constraint effects: value for actors without contacts (now 0) | new effect question | for these effects |
| 14.3 | Endowment/creation targets of nonlinear effects: tie statistic or change statistic | new effect question | for these effects |
| 14.4 | `avXAlt` family listed for symmetric networks, always fails | data question | remove the rows? |
| 14.5 | `cycle4` p=2: statistic sum of sqrt per tie, change statistic of sqrt of total | new effect question | which one? |
| 14.6 | Primary setting effects: statistic of another kind than the change statistic | definition | which one? |
| 14.7 | `transRecTrip2`: change statistic is half the change of the statistic | definition | parameter scale |
| 14.8 | Brute-force check of all change statistics; generic alter-function effects and `XXW` | definition | elementary or whole change? |

## 1. Effect definitions: description, manual and C++ code

For each effect three things should agree:

- the **description**: the effect name in `allEffects` and the text of the
  manual (`docs/manual/RSiena_Manual.tex`);
- the **formula** $s_i(x)$ in the manual;
- the **C++ code**, which has three parts that must fit together:
  - `calculateContribution()`: the *change statistic*, how much $s_i$ changes
    when ego $i$ toggles the tie to $j$. This alone defines the model (the
    choice probabilities), and so what the parameter means;
  - `tieStatistic()` or `egoStatistic()`: the statistic summed over the
    actors, used as target by the method of moments and printed in the
    output;
  - `endowmentStatistic()`, `creationStatistic()`: the targets of endowment
    and creation effects: by default the same tie statistics, summed over the
    lost (gained) ties and computed in the network at the start of the
    period (`docs/manual/Siena_algorithms.tex`, "A convenience method ...").

Two facts help to judge how serious a difference is:

- For the method of moments, a target statistic that is a constant multiple
  of another gives the same estimates; only the printed target changes.
  Maximum likelihood does not use the target statistics at all.
- If the change statistic is $c$ times the change of the manual's
  $s_i$, then the estimated parameter is $1/c$ times the parameter of the
  manual's formula. That changes how the parameter must be interpreted, not
  the fit.

### 1.1 `outAct.c` endowment: the statistic was cut to an integer (bug, fixed in 1.7.2)

**Fixed in branch 1.7.2** (`double outdeg`, test `tests/endowment.R`); kept here
because estimates of an `outAct.c` endowment parameter from earlier versions
differ (see "Effect on results").

**Where:** `src/model/effects/OutdegreeActivityEffect.cpp`, line 106, in
`OutdegreeActivityEffect::endowmentStatistic(Network *)`. The code was

```cpp
int outdeg = (pStart->outDegree(i) - this->lcentering);
statistic += outdeg * pLostTieNetwork->outDegree(i);
```

**What it should be.** The endowment statistic of the outdegree activity
effect is $\sum_i (d_i - c) \, \ell_i$, where $d_i$ is the out-degree of $i$
at the start of the period, $\ell_i$ the number of ties $i$ lost and $c$ the
centering constant (the mean out-degree for `outAct.c`, 0 for `outAct`).

**What the code does.** `outdeg` is an `int`, so $d_i - c$ is cut to an
integer (towards zero): 0.71 becomes 0, -1.29 becomes -1. For `outAct`
($c = 0$) nothing is lost. For `outAct.c` the statistic is wrong.

**Checked.** s501 to s502, `outAct.c` as endowment effect: $c = 2.29$; the
statistic should be 39.76, the code gives 19 (the target is printed as -19,
see 1.6). The generic actor-statistics path (1.6) computes 39.76. No other
effect stores a centered value in an integer (searched all
`src/model/effects/*.cpp`).

**Effect on results.** The method of moments uses this function for the
observed and for the simulated statistics, so the estimator is still a
method-of-moments estimator, but of a rounded, less informative statistic;
estimates and standard errors of an `outAct.c` endowment parameter differ from
what the documented statistic gives.

**Done.** `double outdeg = ...`; `tests/endowment.R` checks that the target
of `outAct.c` (endowment) on s501/s502 is -39.76 (the old code gave -19).

### 1.2 `degAbsDiffX`, `degPosDiffX`, `degNegDiffX`: offered as endowment effects, refused by C++

**Where:** `data/allEffects.csv` has `endowment = TRUE` for these three
effects in the groups `covarNonSymmetricObjective`, `covarSymmetricObjective`
and `covarBipartiteObjective`. `src/model/effects/CovariateEgoDiffEffect.cpp`,
line 114:

```cpp
"Positive/negative outdegree covariate difference effect: Endowment effect not supported."
```

**What happens.** `getEffects()` creates endowment rows for these effects,
`includeEffects(..., type = "endow")` accepts them, and `siena()` stops in the
C++ code with the message above.

**Suggestion.** Set `endowment` to `FALSE` for these rows of
`allEffects.csv` (then `includeEffects()` says "it exists with type eval"),
or implement the endowment statistic. The other effects whose C++ refuses
endowment (`IndTies`, `crossXOutAct`, `nbrDist2`, `nbrDist2twice`) already
have `endowment = FALSE`.

### 1.3 `cycle4`: three different definitions

**Where:** manual, lines 9964 to 9973 (`RSiena_Manual.tex`);
`src/model/effects/FourCyclesEffect.cpp`.

**The description** says "number of four-cycles".

**The manual formula**, for two-mode and non-directed networks:

$$s_i(x) = \tfrac14 \sum_{j,k,h \text{ all different}} x_{ij} x_{ik} x_{hj} x_{hk},$$

and for parameter 2:

$$s_i(x) = \tfrac12 \sum_j x_{ij} \sqrt{\sum_{k,h} x_{ik} x_{hj} x_{hk}}.$$

Write $C_i$ for the number of 4-cycles that contain actor $i$. In the sum,
each such cycle appears twice (as $(j,k)$ and as $(k,j)$), so the manual's
$s_i = C_i / 2$.

**The C++ code.** `countThreePaths()` gives for each $j$ the number $c_{ij}$
of 4-cycles that the tie $(i,j)$ closes.

- Parameter 1: the statistic (`tieStatistic`, $c_{ij}/4$ summed over the
  ties) is the manual's $\sum_i s_i$. But the change statistic
  (`calculateContribution`) is $c_{ij}$, the change of $C_i$, which is
  **twice** the change of the manual's $s_i$. So the model in the code is
  $f_i = \beta \, C_i$: the parameter is the effect of one more 4-cycle for
  the ego. With the manual's formula ($f_i = \beta \, C_i / 2$) the same model
  has a parameter twice as large.
- Parameter 2: the statistic is the manual's formula, but the change
  statistic is $\sqrt{C_i^{\rm new}} - \sqrt{C_i^{\rm old}}$, the change of
  $\sqrt{C_i}$ (see `preprocessEgo`, which counts $C_i$ "for the sqrt case
  only"). The model is $f_i = \beta \sqrt{C_i}$, a different function from
  $\frac12 \sum_j x_{ij} \sqrt{c_{ij}}$, not a multiple of it. The method of
  moments then fits the model $\beta \sqrt{C_i}$ by the statistic
  $\frac12 \sum_j x_{ij} \sqrt{c_{ij}}$: still a valid estimator, but not the
  usual one in which the statistic matches the model.
- The **total** of the statistic is the number of 4-cycles in the network
  for two-mode networks (each cycle has two senders), and **twice** that
  number for non-directed networks (each cycle has four actors).

**Checked.** Random two-mode network, 12 by 7: target 17 = manual
$\sum_i s_i$ = number of 4-cycles; for every ego and alter the change
statistic divided by the manual's change is exactly 2. Parameter 2: target
18.102 = manual formula; change statistic = change of $\sqrt{C_i}$ exactly.
Random non-directed network with 14 actors: target 38 = manual
$\sum_i s_i$ = 2 × 19 4-cycles; ratio of the change statistics again exactly 2.

**Question.** Which is intended: the parameter per 4-cycle of the ego (then
the manual's formula needs $\frac12$ instead of $\frac14$, and the sqrt
version should read $\sqrt{C_i}$), or the manual's formulas (then the change
statistics need to be halved, and for parameter 2 changed)? Changing the code
changes the estimates of everyone who uses `cycle4` (by a factor 2 for
parameter 1); changing the manual does not.

### 1.4 `cycle4` endowment: divide by 4? (TODO 22)

**Where:** `src/model/effects/FourCyclesEffect.cpp`, lines 226 to 227, in
`tieStatistic()`.

```cpp
// Avoid counting each 4-cycle four times in the evaluation statistic.
// TODO: Is it okay to divide by 4 for endowment statistic as well?
```

**What it refers to.** The same `tieStatistic` serves the evaluation and the
endowment statistic. For evaluation, $\frac14 \sum c_{ij}$ over all ties
turns a count of (tie, cycle) pairs into a count of cycles (see 1.3). For
endowment the sum runs over the lost ties only, so $\frac14 \sum c_{ij}$
over the lost ties counts nothing in particular: a cycle that lost one tie
counts $\frac14$, one that lost two ties counts $\frac12$.

**Checked.** Two-mode example of 1.3: the endowment target is -18.75 =
$-\frac14 \times 75$, where 75 is the number of (lost tie, 4-cycle through
it) pairs at the start of the period.

**Effect on results.** None for the estimates: dividing by 4 multiplies the
statistic by a constant. Only the printed target changes.

**Suggestion.** Keep it and replace the TODO by "the factor 1/4 does not
change the estimates", or use $\sum c_{ij}$ (the change statistics of the
lost ties, which is the usual definition of an endowment statistic) and note
in NEWS that the printed target of `cycle4` endowment effects is 4 times
larger.

### 1.5 `transTies` for non-directed networks: divide by 2? (TODO 23)

**Where:** `src/model/effects/TransitiveTiesEffect.cpp`, line 69.

```cpp
// TODO: Shouldn't we divide by 2 for symmetric networks?
return statistic;
```

**What it refers to.** The manual (line 10006) defines
$s_i(x) = \sum_j x_{ij} \max_h (x_{ih} x_{hj})$. In a non-directed network
each tie $\{i,j\}$ appears twice in $\sum_i s_i$, once for $i$ and once for
$j$. The `density` effect (`DensityEffect.cpp`, line 55) and the distance-2
effects (`DistanceTwoEffect.cpp`, line 241) divide by 2 for non-directed
networks, so that their totals count each tie once; `transTies` and most
other effects do not.

**Checked.** Non-directed network with 8 actors: `density` target 12 (the
number of ties), `transTies` target 12 = $\sum_i s_i$ over ordered pairs.

**Effect on results.** None for the estimates (a constant factor); the
change statistic is not affected. Only the printed target changes.

**Suggestion.** A convention to choose once for all effects of non-directed
networks. Since most effects do not divide, I suggest to keep `transTies` as
it is and replace the TODO by a comment that says so.

### 1.6 Actor statistics of endowment effects differ from the targets

**Where:** internal function `getTheActorStatistics()`
(`R/getActorStatistics.r`); `StatisticCalculator::calculateNetworkEndowmentStatistics()`,
lines 832 to 842; `siena07internals.cpp`, line 1884 (`spec.negate`).

**What the code does.** With `returnActorStatistics = TRUE` the calculator
calls `endowmentStatistic(network, needActorStatistics)`, which goes through
the generic `statistic()` and `tieStatistic()`; without it, it calls
`endowmentStatistic(network)`, which 8 classes override with their own
formula (`BothDegreesEffect`, `CovariateEgoDiffEffect`,
`CovariateIndirectTiesEffect`, `CrossCovariateActivityEffect`,
`DistanceTwoEffect`, `IndegreeActivityEffect`, `OutdegreeActivityEffect`,
`OutdegreeActivitySqrtEffect`). Network endowment targets are negated
(`spec.negate`), actor statistics are not.

**Checked** (s501 to s502 with 5 start ties set missing; three effects on a
non-directed network):

| Effect (endowment) | Target | Sum of actor statistics |
|---|---|---|
| `outAct` | -161 | 161 |
| `outAct.c` | -17 | 37.8 (the target is wrong, see 1.1) |
| `outActSqrt`, `inAct`, `inAct.c`, `inActSqrt`, `transTrip`, `recip` | $-a$ | $a$ |
| `degPlus`, `cycle4`, `transTies` (non-directed) | $-a$ | $a$ |
| behavior `linear` | 71.105 | 71.105 (not negated) |
| behavior `quad` | 3.84 | error "egoEndowmentStatistic not implemented for quad" |

So apart from 1.1 the overriding formulas agree with the generic ones, and
the actor statistics of network endowment effects have the opposite sign of
the targets. Only internal code uses actor statistics.

**Suggestion.** Negate the actor statistics of network endowment effects
like the targets (or document the sign), and add `egoEndowmentStatistic` for
the behavior effects that lack it, before anyone relies on these functions.

### 1.7 `XRecip`: two identical branches

**Where:** `src/model/effects/DyadicCovariateReciprocityEffect.cpp`, lines
39 to 49.

```cpp
if (this->inTieExists(alter))
{
	if (this->constantCovariate() && !this->missing(ego, alter))
	{
		change = this->value(ego, alter);
	}
	else
	{
		change = this->value(ego, alter);
	}
}
```

**What it refers to.** The test for a missing covariate value has no effect.
The main effect `X` (`DyadicCovariateMainEffect.cpp`, lines 42 to 54) uses 0
for a missing value of a constant covariate; `XRecip` was probably meant to
do the same. The statistic (`tieStatistic`, line 64) does exclude missing
values.

**Checked.** A constant dyadic covariate with one missing value, centered
and not centered: the change statistic of the missing pair is 0 for both `X`
and `XRecip`, because the value stored for a missing pair minus the mean is
0. So the branches give the same results today.

**Suggestion.** Write it as in `X`, so it does not depend on how missing
values are stored.

**Since then.** The two branches are now one statement, because the compiler
warns about identical branches (section 6); a comment there points
here. The results are the same; the question of how a missing value should
be treated remains.

### 1.8 `totGwdspFFAlt`, `totGwdspFBAlt`: two identical branches

**Where:** `src/model/effects/TotalGwdspAlterEffect.cpp`, lines 110 to 113.

```cpp
if (this->lforward)
	twoc = this->lpInitialisedTable->get(j);
else
	twoc = this->lpInitialisedTable->get(j);
```

**What it refers to.** The table was already chosen by direction in lines 98
to 101 (two-path table forward, in-star table backward), so both branches
are right. Harmless; the `if` can go.

**Done.** The `if` is gone (it caused a compiler warning, section 6).

## 2. TODO notes in the code

The review counted 30 TODO notes (23 in C++, 7 in R) and numbered them 1 to
24 (some numbers cover two notes); the numbers are kept here. Notes 1 to 13
and 24 are resolved in the branch (see NEWS). Notes 22 and 23 are 1.4 and
1.5 above. These are the others.

### 2.1 TODO 14: change contributions for `interpret_size()` ignore restrictions

**Where:** `src/model/StatisticCalculator.cpp`, lines 717 to 721, in
`calculateNetworkEvaluationStatistics()`, where the static change
contributions are computed.

```cpp
// TODO determine permissible changes
// (see: NetworkVariable::calculatePermissibleChanges())
// TODO allow also bipartite; this requires knowledge of number of alters.
//earlier:					for (int a = 0; a < alters ; a++)
for (int a = 0; a < egos ; a++)
```

**What it refers to.** `interpret_size()` (`R/sienaRI.r`) needs, for every
ego and every possible choice, the change of each effect's statistic. These
are computed here, for all alters.

- *Permissible changes.* Choices the actor could not make are included:
  `upOnly`/`downOnly`, `MaxDegree`, inactive actors under composition change,
  settings. `interpret_size()` removes only structural values, in R
  (`sienaRI.r`, lines 224 to 229). So the relative importances average over
  choices that were not possible.
- *Two-mode networks.* The loop runs over `egos` positions: position
  `alters` is "no change" (0), positions after it are `NaN`. When the second
  mode has as many or more nodes than the first, the last alters and the
  "no change" option are missing. Checked: 5 senders and 8 receivers give 5
  values per ego instead of 9. `interpret_size()` stops in this case
  (`sienaRI.r`, line 136, "does not work for bipartite networks with second
  mode >= first mode"), so users get an error, not wrong numbers.

**Suggestion.** Allocate `alters + 1` values per ego for two-mode networks
(the R side then needs the same length, `sienaRI.r` lines 134 to 141 and
258), and either pass the permitted changes from
`calculatePermissibleChanges()` or set them to `NA` in R as is done for
structural values. Needs a decision whether impossible choices should count
in the relative importance.

### 2.2 TODO 15: no change contributions for endowment and creation effects

**Where:** `src/siena07internals.cpp`, lines 1657 to 1661.

```cpp
// todo At the moment, change contributions cannot be calculated for endowment or creation effects
// modifications in the corresponding methods (calculateNetworkEndowmentStatistics, calculateNetworkCreationStatistics,
// and calculateBehaviorStatistics) in StatisticCalculator.cpp would be necessary!!!
//if (strcmp(effectType, "eval") == 0 || strcmp(effectType, "endow") == 0 || strcmp(effectType, "creation") == 0)
if (strcmp(effectType, "eval") == 0)
```

**What it refers to.** `interpret_size()` stops for models with endowment or
creation effects (`sienaRI.r`, line 38). Supporting them needs the change
contributions of these effects, which are nonzero only for some choices: an
endowment effect only for dropping an existing tie (or lowering a behavior),
a creation effect only for creating one.

**Question.** How should the relative importance of an effect be defined
when it applies to only some of the choices? Once that is decided, the C++
part is the three functions named in the note.

### 2.3 TODO 16: maximum likelihood for symmetric model types 4 to 6 has no derivatives

**Where:** `src/model/variables/NetworkVariable.cpp`, lines 2615 to 2619.

```cpp
// TODO no derivatives for symmetric models yet
// if (this->pSimulation()->needDerivatives())
// {
// 	this->accumulateDerivatives();
// }
```

**What it refers to.** For non-directed networks with model type 4, 5 or 6
(`BFORCE`, `BAGREE`, `BJOINT`: both actors take part in the decision), the
maximum likelihood algorithm gets scores but no derivatives. Maximum
likelihood estimates the derivative matrix from these derivatives, and uses
it for its steps and for the standard errors. R allows this combination; it
stops only for the double-step types 7 to 10 (`sienaModelCreate.r`, line
408), and `initializeFRAN.r` (lines 523 to 527) has the stop commented out.

**Checked.** Non-directed network with 25 actors, `density` and
`transTriads`, `maxlike = TRUE`: model type 2 converges (rate 2.85, SE
0.42); model type 4 stops in phase 2 with "thetaBound should be set higher"
(the rate went to 50, the `transTriads` parameter stayed at 0). This is what
a missing part of the derivative matrix would cause; I have not proven that
it is the only cause.

**Suggestion.** Until the derivatives exist, stop in R with a clear message
for `maxlike = TRUE` and model types 4 to 6 (as for 7 to 10).

### 2.4 TODO 17: settings steps with only "no change"

**Where:** `src/model/variables/NetworkVariable.cpp`, lines 1283 to 1292, in
`calculateTieFlipProbabilities()`.

```cpp
// TODO: check correctness
if (this->stepType() != -1)
{
	lsettings[stepType()]->initPermittedSteps(lpermitted);
	// if there is only one permissible change (ego) return
	if (!lsettings[stepType()]->validate(lpNetwork))
	{
		return;
	}
}
```

**What it refers to.** In a settings model each ministep first picks a
setting (universal, primary, ...). The choices are then the alters in that
setting that are also permitted (`lpermitted`, from
`calculatePermissibleChanges()`), plus "no change". If only "no change" is
left, `validate()` is false and the function returns without computing the
probabilities. The simulation (`makeChange`, lines 722 to 728) then records
an unsuccessful change and terminates the setting.

**What I found.**

- The maximum likelihood ministeps (`randomMiniStep`, line 2996, and
  `probability`, line 2627) call this function too, but do not check
  `validate()` and do not terminate the setting. Checked: `maxlike = TRUE`
  with a settings model stopped with the C++ error "setting has not been
  terminated". If `validate()` fails there, they would also use
  probabilities left from an earlier call. The branch now stops in R with
  "Maximum likelihood estimation is not possible for a settings model".
- Open question: is a ministep in which the setting allows only "no change"
  correctly treated as an unsuccessful change that still counts towards the
  rate?

### 2.5 TODO 18: which settings add to the rate; the rate score of settings

**Where:** `src/model/variables/DependentVariable.cpp`, lines 958 to 967.

```cpp
double DependentVariable::settingRate() const
{
	double settingRate = 0;
	// TODO: check if 1 or 0 to n
	for (int i = 0; i < this->lnumberSettings; i++)
```

**What it refers to.** Whether the rate of the universal setting (setting 0)
belongs in the total rate.

**What I found.** It does, so the loop from 0 is right: with settings, the
basic rate parameters are replaced by one rate parameter per setting
(`R/effects.r`, lines 553 to 578, "universal setting rate", "primary setting
rate"), and the basic rate is set to 0 (`DependentVariable.cpp`, line 674).
The rate of actor $i$ is then $(\sum_s \rho_s) \cdot$ (covariate, behavior,
structural and diffusion factors) (lines 782 to 786).

**A related point to check.** The score of a setting rate parameter (lines
1017 to 1026) subtracts `tau * nonSettingsRate()`, and `nonSettingsRate` is
$\sum_i$ covariate factor × structural factor (line 720). The derivative of
the total rate with respect to $\rho_s$ also contains the behavior factor
(`behaviorVariableRate`) and the diffusion factor. Diffusion rate effects
belong to behavior variables, which have no settings, so only the behavior
factor matters: for a network with settings and a rate effect of a behavior
variable, the scores of the setting rate parameters would be wrong. The
method of moments estimates the derivative matrix from the scores, so the
standard errors would be affected. Not checked numerically.

**Suggestion.** Replace the TODO by "setting 0 is the universal setting,
whose rate replaces the basic rate", and add the behavior factor to
`lnonSettingsRate` if the analysis above is right.

### 2.6 TODO 19: rates that depend on behavior (already done)

**Where:** `src/model/variables/DependentVariable.cpp`, lines 683 to 685.

```cpp
// TODO: Behavior variables change all the time, so I'm not sure
// it is enough to update the covariate rates at the start of the
// period only. Amended 25/11/2010 RR
```

**What I found.** The note is out of date (my review list called it
"possibly a modelling error"; that was wrong). Since the change of 2010 the
behavior part of the rate is not in the factors computed at the start of the
period (the old loop is commented out in `updateCovariateRates()`, lines 873
to 885). It is computed from the current behavior values by
`behaviorVariableRate(i)` (lines 933 to 951), and `constantRates()` (line
765) is false when there are such effects, so the rates are recomputed at
every ministep.

**Suggestion.** Remove the TODO and the commented-out loop.

### 2.7 TODO 20: "set leavers back" in parallel mode

**Where:** `src/model/StatisticCalculator.cpp`, lines 1216 to 1218, in
`calculateNetworkRateStatistics()`.

```cpp
// Duplicate the current network and remove those ties that are
// missing at either end of the period. TODO set leavers back.
// (Is the TODO not done for the current network?)
```

**What I found.** It is done, before the statistics are computed:
`EpochSimulation::setLeaversBack()` (`EpochSimulation.cpp`, lines 367 to 368
and 536 to 560) resets the ties of all inactive actors to their values at the
start of the period, at the end of each simulated period with composition
change. The state the calculator gets is that reset state, in both modes.
Since `parallelrun = FALSE` is no longer taken as "given" (TODO 1, see
NEWS), parallel mode is used only when asked for (`parallelTesting`).

**Suggestion.** Replace the TODO by a reference to `setLeaversBack()`, if you
agree.

### 2.8 TODO 21: missing and structural ties in the setting network

**Where:** `src/siena07internals.cpp`, lines 545 to 556, in
`setupOneModeGroup()`.

```cpp
for (TieIterator tie = l.pLayer()->ties(); tie.valid(); tie.next()) {
	pSettingNetwork->tieValue(tie.ego(), tie.alter(), obs, 1);
	// TODO ignore missing and structural?
	pSettingNetwork->missing(tie.ego(), tie.alter(), obs, 0);
	pSettingNetwork->structural(tie.ego(), tie.alter(), obs, 0);
}
```

**What it refers to.** For the primary setting, the code builds a network
for each observation (the primary layer of the observed network) and stores
it as data. Every tie of it is marked "not missing, not structural". The
observed network it is built from has its missing ties already imputed. So a
primary-setting tie that exists only because of an imputed or structural
tie is treated as observed.

**Question.** Should such ties be marked missing (or structural) in the
setting network? That depends on how the setting network is used in the
statistics, which I did not trace further.

## 3. Settings models: state of the code

No test and no example of the package uses a settings model, and the
following were broken without anyone noticing. They are fixed in branch
`robert`, with `tests/data_setup.R`:

- `getEffects()` (and `make_specification()`) stopped for every data set
  with settings, since version 1.3.12 (October 2022):
  `describeTheSetting()` had `rownames(dts) <- 1:seq_len(dtsn)`, and `dtsn`
  is a character vector.
- With one dependent variable and `cond` not given, estimation was
  conditional, which settings do not allow; `siena()` stopped after a long
  run with "Unlikely to terminate this epoch: more than 1000000 steps". The
  check in `initializeFRAN()` meant for this never ran (it looked for
  `depvars` in a `sienaGroup`), and its message said the opposite of what was
  meant ("requires conditional estimation"). Now `cond` defaults to `FALSE`
  for settings models, and `cond = TRUE` gives a clear error.
- `maxlike = TRUE` stopped in C++ ("setting has not been terminated"); now a
  clear error in R (see 2.4).
- The C++ setup printed each setting ("universal universal up") when the
  data were set up; the order of the settings (universal first, primary
  second) is now checked with a clear message.

**Observation.** s501 to s502 with settings from `createSettings()` and the
effects `density`, `recip`, `transTrip`, default algorithm: with seed 1
phase 2 stopped with "thetaBound should be set higher" (primary setting rate
above 50); with seed 2 it ran through but did not converge (largest
convergence t-ratio 0.29; universal setting rate 3.43 with SE 2.52). This
may be the data, but together with 2.4, 2.5 and 2.8 I suggest an example with
settings that is known to work, as a test.

## 4. Files written into the working directory

The CRAN policy asks packages not to write anywhere but the temporary
directory unless the user asks for it. R CMD check reports
`PartialBayesResult.RData` in the check directory.

| Function | File | When | Where in the code |
|---|---|---|---|
| `siena()` | `<data name>_out.txt` | always, unless `outputName` is given (a message says so) | `R/siena07.r`, line 83 |
| `siena07()` | `Siena.txt` | always (`projname = "Siena"` by default) | `R/sienaModelCreate.r`, line 251; `R/siena07.r`, line 488 |
| `multi_siena()` | `PartialBayesResult.RData` | every `saveFreq = 100` iterations by default (no longer for `saveFreq <= 1`: one save ignored it, fixed) | `R/multi_siena.r`, line 1578; calls at 2205 to 2345 |
| `multi_siena()` | `ErrorPartialBayesResult.RData` | when the log-likelihood is `NA` | `R/multi_siena.r`, line 956 |
| `multi_siena()` | `startupGlobal.RData` | when the initial estimates diverge, before `stop()` | `R/multi_siena.r`, lines 2744 and 3182 |

`siena08()` writes only with `file = TRUE`; `write_report()` and
`siena_table()` write because the user asks for it. Under R CMD check
`siena()` already uses `tempfile()` (`R/siena07.r`, line 72).

**Suggestion.**

- `siena()` and `siena07()`: by default write to `tempdir()`, and print the
  path (or write no file at all) unless `outputName` or `projname` is given.
- `multi_siena()`: `saveFreq = 0` by default, or save into `tempdir()` and
  give the path in a message.
- The two error cases: save into `tempdir()` and put the path into the error
  message.

This changes what users find in their working folder after a run, so it
needs your decision and a NEWS entry.

## 5. How to repeat the main checks

Built from branch `robert`; internal functions with `RSiena:::`.

```r
library(RSiena)

## 1.1 outAct.c endowment: the target should be -39.76
dat <- sienaDataCreate(friends = sienaDependent(array(c(s501, s502),
	dim = c(50, 50, 2))))
eff <- setEffect(getEffects(dat), outAct.c, type = "endow")
tg <- RSiena:::getTargets(dat, eff)
tg[nrow(tg), 1]                               # -39.76 (-19 before the fix)
act <- RSiena:::getTheActorStatistics(dat, eff)[[1]][[2]]
sum(act[[length(act)]])                       # 39.76

## 1.2 degAbsDiffX as endowment effect
dat2 <- sienaDataCreate(friends = sienaDependent(array(c(s501, s502),
	dim = c(50, 50, 2))), alc = coCovar(s50a[, 1]))
eff2 <- setEffect(getEffects(dat2), degAbsDiffX, interaction1 = "alc",
	type = "endow")                           # accepted
RSiena:::getTargets(dat2, eff2)               # C++ error

## 1.3 cycle4: change statistic and manual formula, two-mode network
set.seed(1)
n <- 12; m <- 7
b1 <- matrix(rbinom(n * m, 1, 0.4), n, m)
b2 <- matrix(rbinom(n * m, 1, 0.4), n, m)
dat3 <- sienaDataCreate(bnet = sienaDependent(array(c(b1, b2),
	dim = c(n, m, 2)), type = "bipartite", nodeSet = c("S", "R")),
	nodeSets = list(sienaNodeSet(n, "S"), sienaNodeSet(m, "R")))
eff3 <- setEffect(getEffects(dat3), cycle4)
s_manual <- function(x, i) {                  # manual formula, parameter 1
	tot <- 0
	for (j in 1:m) for (k in setdiff(1:m, j)) for (h in setdiff(1:n, i))
		tot <- tot + x[i, j] * x[i, k] * x[h, j] * x[h, k]
	tot / 4
}
cc <- RSiena:::getChangeContributions(dat3, eff3)[[1]][[1]][[2]]
x <- b1; x[1, 2] <- 1 - x[1, 2]
cc[[1]][2] / (s_manual(x, 1) - s_manual(b1, 1))  # 2 (for any ego and alter
                                                   # where the change is not 0)

## 2.3 maximum likelihood, non-directed network, model type 4
set.seed(5); n <- 25
u <- function(a) { a[lower.tri(a)] <- t(a)[lower.tri(a)]; diag(a) <- 0; a }
s1 <- u(matrix(rbinom(n * n, 1, 0.15), n)); s2 <- s1
flip <- sample(which(upper.tri(s1)), 30); s2[flip] <- 1 - s2[flip]; s2 <- u(s2)
dat4 <- sienaDataCreate(snet = sienaDependent(array(c(s1, s2),
	dim = c(n, n, 2))))
eff4 <- includeEffects(getEffects(dat4), transTriads)
alg4 <- sienaAlgorithmCreate(projname = NULL, maxlike = TRUE,
	modelType = c(snet = 4), seed = 1, n3 = 200, nsub = 2)
siena07(alg4, data = dat4, effects = eff4, batch = TRUE)
## stops: "thetaBound should be set higher"; with modelType = c(snet = 2)
## it converges
```

## 6. Points from the compiler warnings

All compiler warnings are removed (see `NEWS.md`, Coding); the changes do not
change results. Where a warning pointed at code whose intent is not clear,
it is listed here.

### 6.1 ML move step with behavior ministeps

**Where:** `src/model/ml/MLSimulation.cpp`,
`MLSimulation::smallNeighbourhoodChange()`, called from `move()` (the
Metropolis-Hastings step "move", which has probability 0.2 with
`prML = 2` and 0 with the default `prML = 1`) when `localML` is off.

```cpp
//// Won't work for behaviour and multiplex networks.
bool addToInterval = false;
int ego = pMiniStep2->ego();
int alter = dynamic_cast<NetworkChange *>(pMiniStep2)->alter();
```

**What the code did.** For a behavior ministep the cast gives a null
pointer, and `->alter()` reads through it. The compiler warned about a
possible null dereference here (after inlining). R refuses `prML = 2` for
more than one dependent variable (`initializeFRAN.r`, "Impossible
algorithm-data combination"), but not for a model with only a behavior
variable.

**Checked.** s50a as the only (behavior) dependent variable,
`maxlike = TRUE, prML = 2`: R crashed (access violation), also with the
build before the changes of the review; with `prML = 1` it runs.

**What I did.** If either ministep is not a network ministep, the function
now returns `TRUE`: the choice probability of the other ministep is then
recomputed, which is always correct, only slower. `tests/ml_move.R` checks
that the model runs.

**Question.** Was the move step meant for behavior variables at all? If
so, is there a neighbourhood rule for them (for a behavior variable without
network effects only the ministeps of the same actor change), or should R
refuse `prML = 2` for behavior variables as it does for more than one
variable?

## 7. Commented-out R code: can it be removed?

Comment lines in `R/` whose text is R code (it parses, possibly as part of
a statement, and contains code characters such as `(`, `<-`, `[` or
`$`), as of 10 December 2026: 312 blocks with 531 lines
(`TransformScript.R` left out). The rule also catches a few comments that
only look like code (`nfirst = nwarm + 1`), and blocks that belong
together are split where a line of plain text is in between. Some blocks are
kept on purpose (an alternative, or code for debugging); the clearly dead
blocks that were safe to judge (in `NetworkVariable.cpp`,
`initializeFRAN.r`, `printDataReport.r` and `sienaTimeTest.r`) are
already removed (see NEWS).

**Question.** Can these be removed? If a block should stay, a line saying
why would help the next reader. Lines are those of branch `robert` on 10
December 2026.

**Blocks of 3 or more lines** (47 blocks, 212 lines):

| File | Lines | n | First line |
|---|---|---|---|
| `bayesTest.r` | 94-98 | 5 | `vio <- vec1[vec1 %in% c(3,4)] == 3 # could be called z$varyingInObject` |
| `bayesTest.r` | 270-272 | 3 | `tpar<- rep(NA,length(b))` |
| `effects.r` | 195-201 | 7 | `{` |
| `effects.r` | 203-205 | 3 | `}` |
| `effects.r` | 263-267 | 5 | `for (jj in seq_along(xx$depvars))` |
| `effects.r` | 269-271 | 3 | `objEffects <-  rbind(objEffects, tmp$objEff)` |
| `effects.r` | 1431-1434 | 4 | `{` |
| `effects.r` | 1443-1447 | 5 | `}` |
| `effectsDocumentation.r` | 28-31 | 4 | `if (any(x$type=="gmm"))` |
| `initializeFRAN.r` | 316-319 | 4 | `if (!is.null(x$settings))` |
| `initializeFRAN.r` | 321-323 | 3 | `{` |
| `initializeFRAN.r` | 1916-1919 | 4 | `struct <- beh %in% c(10, 11)` |
| `initializeFRAN.r` | 2079-2083 | 5 | `name <- attr(depvar, "name")` |
| `iwlsm.R` | 280-283 | 4 | `S <- sum((wresid*w)^2)/rdf` |
| `maxlikec.r` | 409-411 | 3 | `thetaMat <- z$thetaMat # [1,]` |
| `maxlikec.r` | 458-464 | 7 | `if (missing(iterSequence))` |
| `maxlikecalc.r` | 30-32 | 3 | `ps<- ps*nactors/sum(ps==0) ##` |
| `maxlikecalc.r` | 40-42 | 3 | `llik<-nactors*lambda - nc*log(lambda) +log(factorial(nc))-` |
| `maxlikecalc.r` | 103-105 | 3 | `cdscore<- c(-lambda,sc)` |
| `maxlikecalc.r` | 120-124 | 5 | `gradsc <- sapply(grad, function(x)x$sc)` |
| `multi_siena.r` | 115-118 | 4 | `z$ThinEtaScores[z$iimain, ,] <<-` |
| `multi_siena.r` | 304-308 | 5 | `if(change)` |
| `multi_siena.r` | 1708-1710 | 3 | `cat("Initial global model estimates\n")` |
| `multi_siena.r` | 2238-2240 | 3 | `cat("thetaMat = \n")` |
| `multi_siena.r` | 2281-2284 | 4 | `print(round(z$SigmaTemp,4))` |
| `multi_siena.r` | 2392-2396 | 5 | `if (!storeAll)` |
| `multiprint.r` | 36-39 | 4 | `mynames <- colnames(mymat)` |
| `phase1.r` | 176-180 | 5 | `covi <- sum(sapply(1:dim(z$sf2)[2], function(m){cov(z$sf2[,m,i], z$ssc` |
| `phase1.r` | 372-380 | 9 | `z$phase1devs <- z$sf` |
| `phase2.r` | 278-281 | 4 | `Report(paste("z$theta: ", "\n"), cf)` |
| `phase3.r` | 775-777 | 3 | `{` |
| `printInitialDescription.r` | 318-323 | 6 | `diag(dyadTable) <- diag(dyadTable) / 2` |
| `robmon.r` | 129-132 | 4 | `if (!is.null(x$FRANname) && x$FRANname != "simstats0c")` |
| `RSienaRDocumentation.r` | 146-157 | 12 | `{` |
| `siena07.r` | 387-392 | 6 | `if (TRUE)` |
| `siena07.r` | 394-396 | 3 | `{` |
| `sienaeffects.r` | 275-278 | 4 | `if (any(x$netType[c(effect1, effect2, effect3)] == "continuous"))` |
| `sienaeffects.r` | 659-666 | 8 | `if (twoway && nchar(tmpname) < 38)` |
| `sienaeffects.r` | 746-748 | 3 | `if (any(inters$interactionType != "OK"))` |
| `sienaRI.r` | 813-815 | 3 | `if (is.null(f$exog) \|\| !is.list(f$exog)) {` |
| `sienaRI.r` | 817-824 | 8 | `higher <- attr(f, "allHigher")` |
| `sienaTimeTest.r` | 90-93 | 4 | `if (any(grepl("Dummy", fitEffects$effectName[use])))` |
| `sienaTimeTest.r` | 100-103 | 4 | `if (x$maxlike \|\| x$FinDiff.method)` |
| `sienaTimeTest.r` | 689-691 | 3 | `cat("\n\nNote that these effect-wise tests have a different form")` |
| `simstatsc.r` | 74-77 | 4 | `##	if (TRUE)` |
| `zzz.R` | 40-43 | 4 | `cat(pkgname,pkgpath,'\n')` |
| `zzz.R` | 51-54 | 4 | `.Last.lib <- function(libpath)` |

**Shorter blocks** (1 or 2 lines; 319 lines), by file (lines in that file) and line numbers:

- `bayesTest.r` (3): 91-92, 534
- `effects.r` (21): 35, 87, 191-192, 1437, 1439-1440, 1450, 1773, 1775, 1779, 2114-2115, 2121-2122, 2232, 2239, 2296, 2365, 2372, 2459
- `effectsDocumentation.r` (1): 17
- `effectsMethods.r` (3): 174, 180, 561
- `influenceTables.r` (1): 139
- `initializeFRAN.r` (16): 370, 441, 487, 514, 530-531, 534, 763, 816, 839, 1035, 1173, 1178, 1558, 1572, 2221
- `iwlsm.R` (5): 138, 162, 196, 278, 287
- `maxlikec.r` (7): 60-61, 72-73, 261, 385, 414
- `maxlikecalc.r` (16): 6, 51-52, 63, 69, 74, 83, 85-86, 101, 107, 109, 114-115, 137-138
- `multi_siena.r` (37): 35, 37-38, 851, 878-879, 1031, 1462-1463, 1465, 1468, 1472-1473, 1481, 1717, 2242-2243, 2254-2255, 2338, 2415, 2579, 2589, 2811, 2814, 3007, 3235, 3237, 3318, 3432-3433, 3469, 3659, 4114, 4127, 4130, 4133
- `multiGOF.r` (1): 41
- `multiprint.r` (9): 48, 51, 68, 148-149, 177, 230, 324-325
- `observationErrors.r` (3): 21, 121, 164
- `phase1.r` (3): 204, 322, 410
- `phase2.r` (10): 52, 120, 153, 183, 296-297, 442-443, 529-530
- `phase3.r` (7): 163, 290, 381, 466, 771, 999, 1068
- `print01Report.r` (6): 140, 1175, 1193, 1215, 1218, 1221
- `print07Report.r` (2): 231, 233
- `printDataReport.r` (2): 35-36
- `printInitialDescription.r` (4): 266, 312, 325, 424
- `robmon.r` (8): 155, 161, 163-164, 167, 169, 172, 463
- `RSienaRDocumentation.r` (9): 17-18, 43-44, 72, 110, 125-126, 242
- `selectionTables.r` (2): 163, 426
- `siena07.r` (15): 73, 75, 263-264, 385, 420-421, 539-540, 596, 609, 621, 823, 825, 902
- `siena07gui.r` (2): 36, 121
- `siena08.r` (7): 145, 276-277, 279, 450, 521, 849
- `sienaDataCreate.r` (40): 67, 69, 242, 335, 582-583, 586-587, 589, 614, 755-756, 1159-1160, 1258, 1287, 1486, 1703, 1722, 1767, 1789-1790, 2053, 2117, 2151-2152, 2155, 2157, 2159, 2167, 2170, 2176, 2180, 2225, 2286, 2384, 2430, 2440, 2460-2461
- `sienaeffects.r` (2): 750, 776
- `sienaGOF.r` (20): 26-27, 309, 555, 667, 694, 855-856, 859-860, 863-864, 867-868, 871-872, 1097, 1201, 1247, 1392
- `sienaModelCreate.r` (12): 155-156, 165, 176, 235, 258-259, 440, 454-455, 464, 475
- `sienaprint.r` (4): 500, 1389, 1393-1394
- `sienaRI.r` (4): 23, 176, 178, 310
- `sienaRIDynamics.r` (9): 210, 225-226, 233, 235, 244, 251, 536, 556
- `sienatable.r` (4): 230, 242, 712-713
- `Sienatest.r` (3): 70, 256-257
- `sienaTimeTest.r` (5): 745, 772, 787, 813, 865
- `sienautils.r` (5): 61, 63, 65, 549, 712
- `simstatsc.r` (5): 18, 67, 79, 81, 152
- `zzz.R` (6): 12, 16, 29-30, 33, 35

**Switched-off code.** `print01Report.r`, the report of the mean structural
dissimilarity for the balance effect: `if ((sum(atts$types == 'oneMode') > 0)
& (FALSE))`, about 65 lines that never run ("dropped in version 1.6.3
because the balance effect is hardly used"). Remove, or keep for a later
switch back on?
## 8. Hidden options that cannot work

Found in the line-by-line review of `R/` (December 2026). These are not
documented, so no user should meet them; they are listed here rather than
removed.

### 8.1 `moreUpdates` and `maxlikecalc.r`

`phase2()` calls `doMoreUpdates()` when the algorithm object has a component
`moreUpdates > 0` (maximum likelihood only). `doMoreUpdates()` uses
`calcgrad()` of `maxlikecalc.r` with `f$Z` and `f$startmat` from the
FRANstore, which nothing sets; the code is written for a model with a rate
and exactly two effects (outdegree and reciprocity) and its own chain format.
It stops with "non-numeric matrix extent":

```r
a <- sienaAlgorithmCreate(maxlike = TRUE, nsub = 1, n3 = 10, seed = 1)
a$moreUpdates <- 1
siena07(a, data = d, effects = getEffects(d), batch = TRUE)
```

The other functions of `maxlikecalc.r` (`calclk`, `calcfn`, `kappa1`,
`kappasigmamu`) are not called anywhere.

**Question.** Can `maxlikecalc.r` and the `moreUpdates` branch of
`phase2()` be removed?

## 9. Generalized Method of Moments: step size in phase 2

`R/phase2.r`, `doIterations()`, GMoM branch: the step is divided by

    maxRatio <- max(abs(change) / ... / (z$pp - sum(!z$fixed & !z$gmmEffects)))

`z$pp - sum(!z$fixed & !z$gmmEffects)` is the number of fixed parameters
plus GMoM statistics. Without GMoM the same truncation divides by the number
of estimated parameters, `sum(!z$fixed)`. With `sum(!z$fixed & !z$gmmEffects)`
(the evident intention) the example of `includeGMoMStatistics()` changed by
up to 0.02, but `tests/newparallel.R` converged worse (largest t-ratio for
convergence above 4, rate 4.30 instead of 6.06). So the branch keeps the
current divisor. Is it intended, or should the divisor be the number of
estimated parameters, with a check of convergence for GMoM models?

## 10. `sienaGOF()`: the one-step Mahalanobis distances drop a term

In the score-test part of `sienaGOF()` (`R/sienaGOF.r`, after
`mmThetaDelta`), `Gradient` and `Gradient_old` are written as

```r
Gradient <- lapply(period, function(i) {
    sapply(thetaIndices, function(j){ ... JacobianCovar ... })
    -2 * JacobianExpStat[[i]] %*% covInvByPeriod[[i]] %*% t(obs - ExpStat)
})
```

Inside `{ }` the line break ends the first expression, so the function
returns only `-2 * ...` (the derivative through the expected value). The
term through the covariance matrix (`sapply` with `JacobianCovar`) is
computed and dropped, and with it all of `ExpStatCovar` and
`JacobianCovar`. The same holds for `ExpStatCovar_old`, which returns only
`- J E' - E J'`.

**Question:** should the gradient be the sum of both terms (the derivative
of the Mahalanobis distance with respect to theta), as the names suggest?
That changes the "one-step" MHD values in `summary.sienaGOF()`. On this
branch nothing is changed: the results are the same as before (the
computation of the dropped term is now one matrix product instead of a
loop over the simulations, so it costs little). If the term is not wanted,
`ExpStatCovar`, `JacobianCovar` and their `_old` versions can be removed.

## 11. Dead code in the last files of the review

Nothing is removed on this branch; these are questions.

- `simstats0c()` (`R/simstatsc.r`): `useStreams` is always `FALSE` (the
  snow streams were dropped, see the comment there), but it is still
  passed to `C_forwardModel` as `!is.null(z$cl) && useStreams`. Can the
  argument be dropped from R and C++?
- `R/zzz.R`: the commented-out `dllpath`, `csvpath`, `library.dynam` and
  `.Last.lib` code. Remove?
- `R/TransformScript.R`: the commented-out code in `algalgorithm()`
  (`n2start`, `mult`, `#browser()`) and the empty `if (is.character(a_value))`
  block. Remove?

## 12. plot.sienaTimeTest: the reference line

`plot.sienaTimeTest()` draws `panel.abline(a = toTest[subscripts[1],
"initial"], reference = TRUE)`, but `toTest` has no column `initial` (it
has `InitialEst`), so `a` is `NULL` and no line is drawn. **Question:**
should this be the initial estimate (`"InitialEst"`) as a horizontal line
(`h =`), or should the call be removed? Not changed on this branch.

## 13. Points from the review of the C++ code (December 2026)

### 13.1 Setting size effects: statistic and contribution disagree

In `SettingSizeEffect.cpp` the tie-flip contribution and the ego statistic
are computed differently:

- the contribution chooses log, sqrt or inverse by the flags of the effect
  name (`settingSizeActLog`, `...Sqrt`, `...Inv`); the statistic chooses log
  or sqrt by the effect parameter (0 = log, 2 = sqrt), so the same effect
  with another parameter has a statistic of another kind than its
  contributions;
- the contribution uses `log(c + 1)`, the statistic `log(size)`;
- the contribution transforms only values `>= 1`, the statistic values
  `> 0`.

Branch 1.7.2 corrects only `settingSizeActInv` (its statistic was
`log(size)`; see NEWS). **Question:** which definition is meant for the
others? The manual does not describe these effects.

### 13.2 Two-mode networks with fewer than two permitted alters

`NetworkVariable::calculateTieFlipProbabilities` (about line 1515): for a
two-mode network with `sumPermitted < 2`, the no-change probability is set
to 1 and the total to 1, while the probability of the one permitted alter
(if there is one) is kept, so the probabilities can sum to more than 1.
**Question:** intended?

### 13.3 Dead code

- `primarySetting()` in `network/NetworkUtils.cpp` has no callers.
- `PrimaryLayer::onTieIntroductionEvent` passes `-1` for two-mode networks
  where `+1` is meant; both two-mode functions throw "not implemented", so
  it has no effect. Remove the two-mode branches?
- `DiffusionEffectValueTable` (`model/variables`) is never used (no file
  creates one). Remove it?
- `DistanceTwoLayer::onTieIntroductionEvent` had the same `-1` for two-mode
  networks (now `1`); unreachable, because distance-two layers are only made
  for one-mode networks.
- `CommonNeighborIterator::reset` does not skip non-matching actors; the
  method has no callers.

### 13.4 `HigherFilter`: the symmetric case looks reversed

`src/model/filters/HigherFilter.cpp` (constructor) sets
`lsymm = net2 symmetric && net1 not symmetric`, and then also forbids
withdrawing the tie i -> j of the owner network net1 when net2 has the tie
j -> i. For a symmetric net2 that check is redundant (its in-ties equal its
out-ties). The case that needs it is the opposite one: a symmetric net1
(the higher network) and a directed net2, where removing i - j must be
forbidden when net2 has j -> i. `DisjointFilter` uses that orientation
(`net1 symmetric && net2 not symmetric`).

`sienaDataCreate()` only flags constraints for pairs that are both
symmetric or both directed, so normally `lsymm` is false and nothing
happens. But `make_constraint(x, net1, net2, "higher", TRUE)` accepts every
pair, also a mixed one; the constraint is then not respected for a
symmetric net1. Question: should `make_constraint()` refuse mixed pairs, or
should `lsymm` be `net1 symmetric && net2 not symmetric` (as in
`DisjointFilter`)? Not changed.

### 13.5 Small points

- With settings, `DependentVariable::initialize` sets the basic rate to 0,
  and `accumulateRateScores` still divides by it for the basic rate score.
  Settings models have no basic rate statistic, so the score (infinite or
  NaN) is never read.
- `DependentVariable::initializeRateFunction` accepts a diffusion rate
  effect `susceptCovar`, which is not in `allEffects.csv` (only
  `susceptAvCovar`, the only name `StatisticCalculator` knows).

### 13.6 Generic alter functions in the simulated state (GMoM)

`AlterFunction` has two `initialize` versions: one for the observed state
and one that also gets the simulated state (used by the generalized
method of moments). Only `NetworkAlterFunction`, `InStarFunction`,
`OutTieFunction`, `MixedNetworkAlterFunction` and `MixedTwoStepFunction`
override the simulated-state version. The composites (`ProductFunction`,
`SumFunction`, `ConditionalFunction`, `EgoFunction`, ...) do not pass it on
to their parts, and functions that set a table only in the observed-state
version (`TwoPathFunction`, `GwespFunction`, ...) leave it unset. No GMoM
effect uses them today, so nothing goes wrong. Done: the base
simulated-state version now calls the observed-state version instead of
doing nothing. Question: should every function, the composites included,
support the simulated state, or should a GMoM effect built from an
unsupported function be refused when it is created?

### 13.7 `IntAlterFunction::intValue` is dead code

It is never called. Thirteen classes inherit it (privately).
`MixedTwoStepFunction::intValue` ignores the truncation parameter, so it
would be wrong if it were ever used. Remove the interface?

### 13.8 `homXTransTrip`, mixed version: missing value of the ego

`HomCovariateMixedTwoPathFunction` with missing values excluded checks h
and the alter for missing values, but not the ego; when the ego's value
is missing, its imputed value is compared. The one-mode versions check
the ego too. Should the mixed version also check the ego?
## 14. New Effect Questions

Questions about effects added on this branch (the constraint and
diversity effects, see NEWS); the choices below are implemented, and the
maintainers may want to decide otherwise.

### 14.1 `constraint_alter0`: change statistic and statistic disagree

`constraint_alter0` has the statistic s_i = sum_j x_ij c_j^(-ij), with
c_j^(-ij) the constraint of alter j in the network without the tie
i -> j. Its change statistic for the tie i -> j is c_j^(-ij), as for a
covariate of the alter. This is not exactly the difference of the
statistic with and without the tie, because the tie i -> j can also change
the constraint of i's other alters (through i's number of contacts, when
they are tied to i in the symmetrized versions). So the effect defines the
choice probabilities directly, and method of moments (which uses the
statistic) and maximum likelihood (which uses the change statistic)
estimate slightly different versions of it. `constraint_alter`, which
includes these changes, has no such problem. Kept, with this documented
in the manual. Question: keep, or drop in favor of `constraint_alter`?

### 14.2 Constraint of actors without contacts

Burt's constraint is undefined for an actor without contacts (0/0);
igraph and networkx return NaN. Everett and Borgatti (2020, p. 50) note
that researchers often give such actors constraint 0, and that this is
misleading: 0 suggests an actor full of structural holes, while an
isolate has no access to resources at all. All constraint effects
(`constraint` for networks and behavior, `constraint_alter`,
`constraint_alter0`, `constraintDens`, `constraintHier`) now use 0;
the behavior effect centers on the mean over all actors, isolates
included. Earlier versions on this branch used the observed mean
constraint of the actors with contacts, which makes isolates neutral.
Question: 0, the observed mean, or another value (for example 1, the
constraint of an actor with one contact)?

### 14.3 Endowment and creation targets of nonlinear effects

The model uses the change statistics for endowment and creation. The
targets (method of moments) of the older effects follow another
convention: the sum over the lost (gained) ties of the tie statistic of
the start (end) network. For `outAct` that is d_i - c per lost tie, not
the change statistic 2 d_i - 1 - c; the same for `degPlus` and (in 1.7.2) for
`avDeg`. The new effects `egoDiv*`, `altDiv*` and the constraint network
effects have no tie statistic, so their targets are the sum over the lost
(gained) ties of the change statistic. Both are valid moment statistics.
Question:
should the older nonlinear effects stay as they are?

In branch 1.7.2 the same holds for all effects that have no tie statistic
(`outTrunc`, `outMore`, `outIso`, `outInv`, `antiIso`, `gwdsp*`,
`outXMore`, `degPosDiffX`, ...): `NetworkEffect::summedChangeStatistic`.

### 14.4 Behavior effects listed for symmetric networks

`data/allEffects.csv` has `avXAlt`, `minXAlt`, `maxXAlt`, `totXAlt`,
`avSameXAlt`, `totSameXAlt` in the group `covarSymmetricObjective`, with
names "xxxxxx: alter's (zzzzzz) yyyyyy average". These are behavior
effects (class `AltersCovariateAverageEffect`), but this group belongs to
the network variable, so `getEffects` offers them for each symmetric
network with a covariate, and they always stop with "Data for behavior
variable 'net' expected". They are missing from
`covarNonSymmetricObjective`. Removing the rows changes the effect
numbers for symmetric networks. Question: remove them, or were they
meant for something else?

### 14.5 `cycle4` with parameter 2: statistic and change statistic differ

The manual and `FourCyclesEffect::tieStatistic` define the statistic as
1/2 sum_j x_ij sqrt(c_ij), with c_ij the number of three-paths from i to
j. `calculateContribution` gives the change of sqrt(C_i), with C_i the
number of four-cycles of i. These are different functions, so the
estimation targets do not match the model. Question: which one is meant?

### 14.6 Primary setting effects: statistic and change statistic

`primCompress` and `nonPCompress` (`PrimaryCompressionEffect.cpp`) have
change statistics -log((PD - x_i+) / p) and -log((n - 1 - PD) / p) per
tie inside (outside) the primary setting, but statistics that only count
these ties (-1 each); the `primDegAct*` effects
(`PrimarySettingEffect.cpp`) take the primary setting of the start network
for the statistic and that of the current network for the change. As for
the setting size effects (13.1), the statistic is of another kind than the
contributions. The factory also has a `nonPrimary` effect that is not in
`allEffects.csv` (and whose change statistic would be 0). Question: are
these definitions intended?

### 14.7 `transRecTrip2`: change statistic half the change of the statistic

The manual and the tie statistic define s_i = sum_{j,h} x_ij x_ih x_hj x_jh,
which is symmetric in j and h, so a tie i -> a changes it by
2 sum_h x_ih x_ha x_ah. `calculateContribution` gives FR(a), half of that
(checked for all 134 changing ties of s501: ratio 0.5). The model is the
same with the parameter doubled, so estimates of this parameter are twice
what the manual's statistic implies. Question: halve the statistic (or the
manual's formula), or double the change statistic?

### 14.8 Change statistics compared with the actors' own statistics

`dev/check_change_statistics.R` compares, for all 275 one-mode network
evaluation effects (s50, two covariates, a dyadic covariate), the change
contribution of each tie toggle with the change of the ego's own
statistic. On branch 1.7.2, 53 effects differ (on 1.7.0 also the effects
corrected in 1.7.2). Classified:
- by design, documented: the elementary effects (`transTrip1`,
  `transTrip2`, `XWX1`, `XWX2`, `gwesp*`, the `_ego` effects, `inPop_dya`,
  `Jin`, `Jout`, `sameXVInPop`, `sameXVInPop2`, and `transTrip.FR`,
  `transTrip.FE`, `transTrip.EE`, which the manual in 1.7.2 now calls
  elementary) and the gratification effects (`antiIso`, `antiInIso`,
  `in2Plus`/`antiInIso2`, `in3Plus`);
- the statistic counts each configuration once (`cycle3`, `cycle4`,
  `sharedPop`, `sameXCycle4`, `sameInXCycle4`): only the scale of the
  moments differs;
- the `.c` effects: only because the mean degree used for centering
  changes with the test network (an artefact of the check);
- already asked: `constraint_alter0` (14.1), `primCompress`,
  `nonPCompress` (14.6), `transRecTrip2` (14.7);
- **open**: the generic alter-function effects `inPopX` (misses v_i),
  `outActX` (gives W_i instead of W_i + (x_i+ + 1) v_j), `simDist2`,
  `homXTransRecTrip`, `from.w.ind`: documented as evaluation effects but
  computed with the alter function in the current state, i.e. as
  elementary effects. And `XXW`: the contribution is the sum of an in-star
  term (sum_h w_ih x_jh, the change of the manual's statistic) and an
  out-star term (sum_h x_hi w_hj, the change of other actors'
  statistics), while the statistic is the out-star term only.
Question: should these be documented as elementary (and `XXW`'s statistic
corrected), or should the code count the whole change?
