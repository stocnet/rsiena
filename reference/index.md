# Package index

## Package

- [`RSiena-package`](https://stocnet.github.io/rsiena/reference/RSiena-package.md)
  [`RSiena`](https://stocnet.github.io/rsiena/reference/RSiena-package.md)
  : Simulation Investigation for Empirical Network Analysis

## Make data

Functions to create node sets, dependent variables, covariates,
composition change, and the Siena data objects that combine them.

- [`as_nodeset_rsiena()`](https://stocnet.github.io/rsiena/reference/as_nodeset_rsiena.md)
  [`sienaNodeSet()`](https://stocnet.github.io/rsiena/reference/as_nodeset_rsiena.md)
  : Function to create a node set
- [`as_dependent_rsiena()`](https://stocnet.github.io/rsiena/reference/as_dependent_rsiena.md)
  [`sienaDependent()`](https://stocnet.github.io/rsiena/reference/as_dependent_rsiena.md)
  [`sienaNet()`](https://stocnet.github.io/rsiena/reference/as_dependent_rsiena.md)
  : Function to create a dependent variable for a Siena model
- [`as_covariate_rsiena()`](https://stocnet.github.io/rsiena/reference/as_covariate_rsiena.md)
  : Function to create a covariate object
- [`coCovar()`](https://stocnet.github.io/rsiena/reference/coCovar.md) :
  Function to create a constant covariate object
- [`varCovar()`](https://stocnet.github.io/rsiena/reference/varCovar.md)
  : Function to create a changing covariate object.
- [`coDyadCovar()`](https://stocnet.github.io/rsiena/reference/coDyadCovar.md)
  : Function to create a constant dyadic covariate object
- [`varDyadCovar()`](https://stocnet.github.io/rsiena/reference/varDyadCovar.md)
  : Function to create a changing dyadic covariate object.
- [`as_composition_rsiena()`](https://stocnet.github.io/rsiena/reference/as_composition_siena.md)
  [`as_composition_file_rsiena()`](https://stocnet.github.io/rsiena/reference/as_composition_siena.md)
  [`sienaCompositionChange()`](https://stocnet.github.io/rsiena/reference/as_composition_siena.md)
  [`sienaCompositionChangeFromFile()`](https://stocnet.github.io/rsiena/reference/as_composition_siena.md)
  : Functions to create a Siena composition change object
- [`make_data_rsiena()`](https://stocnet.github.io/rsiena/reference/make_data_rsiena.md)
  [`sienaDataCreate()`](https://stocnet.github.io/rsiena/reference/make_data_rsiena.md)
  : Function to create a Siena data object
- [`make_group_rsiena()`](https://stocnet.github.io/rsiena/reference/make_group_rsiena.md)
  [`sienaGroupCreate()`](https://stocnet.github.io/rsiena/reference/make_group_rsiena.md)
  : Function to group together several Siena data objects
- [`make_constraint(`*`<sienadata>`*`)`](https://stocnet.github.io/rsiena/reference/make_constraint.md)
  [`make_constraint(`*`<sienaGroup>`*`)`](https://stocnet.github.io/rsiena/reference/make_constraint.md)
  [`sienaDataConstraint()`](https://stocnet.github.io/rsiena/reference/make_constraint.md)
  : Function to change the values of the constraints between networks
- [`write_report(`*`<sienadata>`*`)`](https://stocnet.github.io/rsiena/reference/print01Report.md)
  [`print01Report()`](https://stocnet.github.io/rsiena/reference/print01Report.md)
  : Function to produce a basic descriptive report of SIENA data sets

## Specify

Functions to create and change the model specification (effects object).

- [`make_specification(`*`<sienadata>`*`)`](https://stocnet.github.io/rsiena/reference/make_specification.md)
  [`make_specification(`*`<sienaGroup>`*`)`](https://stocnet.github.io/rsiena/reference/make_specification.md)
  [`getEffects()`](https://stocnet.github.io/rsiena/reference/make_specification.md)
  : Function to create a Siena effects object
- [`includeEffects()`](https://stocnet.github.io/rsiena/reference/includeEffects.md)
  : Function to include effects in a Siena model
- [`set_effect(`*`<sienaEffects>`*`)`](https://stocnet.github.io/rsiena/reference/set_effect.md)
  [`setEffect()`](https://stocnet.github.io/rsiena/reference/set_effect.md)
  : Function to change the specification of a Siena model.
- [`set_interaction(`*`<sienaEffects>`*`)`](https://stocnet.github.io/rsiena/reference/set_interaction.md)
  [`includeInteraction()`](https://stocnet.github.io/rsiena/reference/set_interaction.md)
  : Function to create user-specified interactions for a Siena model.
- [`includeTimeDummy()`](https://stocnet.github.io/rsiena/reference/includeTimeDummy.md)
  : Function to include time dummy effects in a Siena model
- [`includeGMoMStatistics()`](https://stocnet.github.io/rsiena/reference/includeGMoMStatistics.md)
  : Function to include GMoM statistics in a Siena model
- [`update_theta(`*`<sienaEffects>`*`)`](https://stocnet.github.io/rsiena/reference/updateTheta.md)
  [`update_specification(`*`<sienaEffects>`*`)`](https://stocnet.github.io/rsiena/reference/updateTheta.md)
  [`updateTheta()`](https://stocnet.github.io/rsiena/reference/updateTheta.md)
  [`updateSpecification()`](https://stocnet.github.io/rsiena/reference/updateTheta.md)
  : A function to update the initial values of the parameters, and a
  function to update an effects object.
- [`effectsDocumentation()`](https://stocnet.github.io/rsiena/reference/effectsDocumentation.md)
  : Function to create a table of documentation of effect names, short
  names etc.
- [`print(`*`<sienaEffects>`*`)`](https://stocnet.github.io/rsiena/reference/print.sienaEffects.md)
  [`summary(`*`<sienaEffects>`*`)`](https://stocnet.github.io/rsiena/reference/print.sienaEffects.md)
  [`print(`*`<summary.sienaEffects>`*`)`](https://stocnet.github.io/rsiena/reference/print.sienaEffects.md)
  : Print methods for Siena effects objects
- [`edit(`*`<sienaEffects>`*`)`](https://stocnet.github.io/rsiena/reference/edit.sienaEffects.md)
  : Allow editing of a sienaEffects object if a gui is available.

## Estimate

Functions to set the algorithm and estimate the parameters.

- [`set_model_saom()`](https://stocnet.github.io/rsiena/reference/set_algorithm_saom.md)
  [`set_algorithm_saom()`](https://stocnet.github.io/rsiena/reference/set_algorithm_saom.md)
  [`set_output_saom()`](https://stocnet.github.io/rsiena/reference/set_algorithm_saom.md)
  [`sienaAlgorithmCreate()`](https://stocnet.github.io/rsiena/reference/set_algorithm_saom.md)
  [`sienaModelCreate()`](https://stocnet.github.io/rsiena/reference/set_algorithm_saom.md)
  : Functions to create objects containing various aspects of algorithm
  specifications for parameter estimation

- [`siena()`](https://stocnet.github.io/rsiena/reference/siena.md)
  [`siena07()`](https://stocnet.github.io/rsiena/reference/siena.md)
  [`estimate_onestep()`](https://stocnet.github.io/rsiena/reference/siena.md)
  : Function to estimate parameters in a Siena model

- [`print(`*`<sienaFit>`*`)`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
  [`summary(`*`<sienaFit>`*`)`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
  [`print(`*`<summary.sienaFit>`*`)`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
  [`coef(`*`<sienaFit>`*`)`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
  [`coefficients(`*`<sienaFit>`*`)`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
  [`print(`*`<coef_siena>`*`)`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
  [`vcov(`*`<sienaFit>`*`)`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
  [`write_result(`*`<sienaFit>`*`)`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
  [`xtable(`*`<sienaFit>`*`)`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
  [`siena_table()`](https://stocnet.github.io/rsiena/reference/sienaFit.md)
  :

  Methods for processing sienaFit objects, produced by `siena`

## Test

Functions for parameter tests, time heterogeneity, and goodness of fit.

- [`test_parameter(`*`<sienaFit>`*`)`](https://stocnet.github.io/rsiena/reference/test_parameter.md)
  [`Wald.RSiena()`](https://stocnet.github.io/rsiena/reference/test_parameter.md)
  [`Multipar.RSiena()`](https://stocnet.github.io/rsiena/reference/test_parameter.md)
  [`testSame.RSiena()`](https://stocnet.github.io/rsiena/reference/test_parameter.md)
  [`score.Test()`](https://stocnet.github.io/rsiena/reference/test_parameter.md)
  : Wald and score tests for RSiena results

- [`print(`*`<sienaTest>`*`)`](https://stocnet.github.io/rsiena/reference/print.sienaTest.md)
  : Print method for Wald and score tests for RSiena results

- [`test_time(`*`<sienaFit>`*`)`](https://stocnet.github.io/rsiena/reference/test_time.md)
  [`sienaTimeTest()`](https://stocnet.github.io/rsiena/reference/test_time.md)
  : Function to assess and account for time heterogeneity of parameters

- [`plot(`*`<sienaTimeTest>`*`)`](https://stocnet.github.io/rsiena/reference/plot.sienaTimeTest.md)
  : Functions to plot assessment of time heterogeneity of parameters

- [`test_gof(`*`<sienaFit>`*`)`](https://stocnet.github.io/rsiena/reference/test_gof.md)
  [`sienaGOF()`](https://stocnet.github.io/rsiena/reference/test_gof.md)
  [`plot(`*`<sienaGOF>`*`)`](https://stocnet.github.io/rsiena/reference/test_gof.md)
  [`descriptives(`*`<sienaGOF>`*`)`](https://stocnet.github.io/rsiena/reference/test_gof.md)
  : Functions to assess goodness of fit for SAOMs

- [`OutdegreeDistribution()`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)
  [`IndegreeDistribution()`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)
  [`BehaviorDistribution()`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)
  [`TriadCensus()`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)
  [`mixedTriadCensus()`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)
  [`dyadicCov()`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)
  [`egoAlterCombi()`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)
  [`egoAlterCovarComb()`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)
  [`AC_Moran()`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)
  [`AC_Geary()`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)
  [`sparseMatrixExtraction()`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)
  [`networkExtraction()`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)
  [`behaviorExtraction()`](https://stocnet.github.io/rsiena/reference/test_gof_auxiliary.md)
  :

  Auxiliary functions for goodness of fit assessment by `test_gof`

## Interpret

Functions to interpret effect sizes, influence, and selection.

- [`interpret_influence(`*`<sienaFit>`*`)`](https://stocnet.github.io/rsiena/reference/interpret_influence.md)
  [`influenceTable()`](https://stocnet.github.io/rsiena/reference/interpret_influence.md)
  : Function to construct influence tables for SAOMs

- [`interpret_selection(`*`<sienaFit>`*`)`](https://stocnet.github.io/rsiena/reference/interpret_selection.md)
  [`selectionTable()`](https://stocnet.github.io/rsiena/reference/interpret_selection.md)
  : Function to construct selection tables for SAOMs

- [`interpret_size(`*`<sienaFit>`*`)`](https://stocnet.github.io/rsiena/reference/interpret_size.md)
  [`print(`*`<siena_sizes>`*`)`](https://stocnet.github.io/rsiena/reference/interpret_size.md)
  [`summary(`*`<siena_sizes>`*`)`](https://stocnet.github.io/rsiena/reference/interpret_size.md)
  [`plot(`*`<siena_sizes>`*`)`](https://stocnet.github.io/rsiena/reference/interpret_size.md)
  :

  Function to assess effect sizes for `siena` results

- [`interpret_size_dynamics()`](https://stocnet.github.io/rsiena/reference/interpret_size_dynamics.md)
  [`plot(`*`<sienaRIDynamics>`*`)`](https://stocnet.github.io/rsiena/reference/interpret_size_dynamics.md)
  : Functions to assess the dynamics of relative importance of effects
  between observation moments

## Meta-analysis

Functions to combine the results of several Siena fits.

- [`combi_sienaFit()`](https://stocnet.github.io/rsiena/reference/combi_sienaFit.md)
  [`print(`*`<combi_sienaFit>`*`)`](https://stocnet.github.io/rsiena/reference/combi_sienaFit.md)
  : Present several fitted Stochastic Actor-oriented models
- [`meta_siena()`](https://stocnet.github.io/rsiena/reference/meta_siena.md)
  [`siena08()`](https://stocnet.github.io/rsiena/reference/meta_siena.md)
  : Function to perform a meta analysis of a collection of Siena fits.
- [`print(`*`<sienaMeta>`*`)`](https://stocnet.github.io/rsiena/reference/print.sienaMeta.md)
  [`summary(`*`<sienaMeta>`*`)`](https://stocnet.github.io/rsiena/reference/print.sienaMeta.md)
  [`print(`*`<summary.sienaMeta>`*`)`](https://stocnet.github.io/rsiena/reference/print.sienaMeta.md)
  [`plot(`*`<sienaMeta>`*`)`](https://stocnet.github.io/rsiena/reference/print.sienaMeta.md)
  [`meta.table()`](https://stocnet.github.io/rsiena/reference/print.sienaMeta.md)
  : Methods for processing sienaMeta objects
- [`funnelPlot()`](https://stocnet.github.io/rsiena/reference/funnelPlot.md)
  : Plot function for a list of sienaFit objects
- [`iwlsm()`](https://stocnet.github.io/rsiena/reference/iwlsm.md)
  [`psi.iwlsm()`](https://stocnet.github.io/rsiena/reference/iwlsm.md) :
  Function to fit an iterated weighted least squares model.
- [`summary(`*`<iwlsm>`*`)`](https://stocnet.github.io/rsiena/reference/summary.iwlsm.md)
  : Summary method for Iterative Weighted Least Squares Models

## Data

Data sets that are included in RSiena.

- [`s50`](https://stocnet.github.io/rsiena/reference/s50.md) : Network
  data: excerpt from "Teenage Friends and Lifestyle Study" data.
- [`s501`](https://stocnet.github.io/rsiena/reference/s501.md) : Network
  1 data: excerpt from "Teenage Friends and Lifestyle Study" data.
- [`s502`](https://stocnet.github.io/rsiena/reference/s502.md) : Network
  2 data: excerpt from "Teenage Friends and Lifestyle Study" data.
- [`s503`](https://stocnet.github.io/rsiena/reference/s503.md) : Network
  3 data: excerpt from "Teenage Friends and Lifestyle Study" data.
- [`s50a`](https://stocnet.github.io/rsiena/reference/s50a.md) : Alcohol
  use data: excerpt from "Teenage Friends and Lifestyle Study" data
- [`s50s`](https://stocnet.github.io/rsiena/reference/s50s.md) : Smoking
  data: excerpt from "Teenage Friends and Lifestyle Study" data
- [`n3401`](https://stocnet.github.io/rsiena/reference/n3401.md)
  [`N3401`](https://stocnet.github.io/rsiena/reference/n3401.md)
  [`N3403`](https://stocnet.github.io/rsiena/reference/n3401.md)
  [`N3404`](https://stocnet.github.io/rsiena/reference/n3401.md)
  [`N3406`](https://stocnet.github.io/rsiena/reference/n3401.md) :
  Network data: excerpt from "Dutch Social Behavior Data Set" of Chris
  Baerveldt.
- [`hn3401`](https://stocnet.github.io/rsiena/reference/hn3401.md)
  [`HN3401`](https://stocnet.github.io/rsiena/reference/hn3401.md)
  [`HN3403`](https://stocnet.github.io/rsiena/reference/hn3401.md)
  [`HN3404`](https://stocnet.github.io/rsiena/reference/hn3401.md)
  [`HN3406`](https://stocnet.github.io/rsiena/reference/hn3401.md) :
  Network data: excerpt from "Dutch Social Behavior Data Set" of Chris
  Baerveldt.
- [`tmp3`](https://stocnet.github.io/rsiena/reference/tmp3.md) : van de
  Bunt's Freshman dataset, time point 3
- [`tmp4`](https://stocnet.github.io/rsiena/reference/tmp4.md) : van de
  Bunt's Freshman dataset, time point 4

## Utilities

- [`transformScript()`](https://stocnet.github.io/rsiena/reference/transformScript.md)
  :

  Function to transform `RSiena` and `multiSiena` scripts

- [`xtable()`](https://stocnet.github.io/rsiena/reference/xtable.md) :
  Access xtable in package xtable

- [`allEffects`](https://stocnet.github.io/rsiena/reference/allEffects.md)
  : Internal data frame used to construct effect objects.

- [`simstats0c()`](https://stocnet.github.io/rsiena/reference/simstats0c.md)
  [`maxlikec()`](https://stocnet.github.io/rsiena/reference/simstats0c.md)
  [`initializeFRAN()`](https://stocnet.github.io/rsiena/reference/simstats0c.md)
  [`terminateFRAN()`](https://stocnet.github.io/rsiena/reference/simstats0c.md)
  : Internal versions of FRAN
