/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: siena07models.h
 *
 * Description: This file contains prototypes for the siena simulation
 * modelling functions called from R
 *****************************************************************************/

#ifndef SIENA07MODELS_H_
#define SIENA07MODELS_H_

#include <Rinternals.h>

extern "C"
{

/**
 * Does one forward simulation for all the data by period within group
 */
SEXP forwardModel(SEXP DERIV, SEXP DATAPTR, SEXP SEEDS,
	SEXP FROMFINITEDIFF, SEXP MODELPTR, SEXP EFFECTSLIST,
	SEXP THETA, SEXP RANDOMSEED2, SEXP RETURNDEPS, SEXP NEEDSEEDS,
	SEXP USESTREAMS, SEXP ADDCHAINTOSTORE, SEXP RETURNCHAINS, SEXP RETURNLOGLIK,
	SEXP RETURNACTORSTATISTICS, SEXP RETURNCHANGECONTRIBUTIONS,
	SEXP RETURNDATAFRAME);

/**
 * Runs several forward simulations in threads (see siena07models.cpp).
 */
SEXP forwardModelThreaded(SEXP NSIMS, SEXP THREADS, SEXP DERIV,
	SEXP DATAPTR, SEXP MODELPTR, SEXP EFFECTSLIST, SEXP THETA,
	SEXP RETURNDEPS);

/**
 * Does some MH steps for a specified group and period.
 * For multiple periods, the loop is always constructed in R.
 */
SEXP mlPeriod(SEXP DERIV, SEXP DATAPTR,
	SEXP MODELPTR, SEXP EFFECTSLIST,
	SEXP THETA, SEXP GROUP, SEXP PERIOD,
	SEXP NRUNMH, SEXP ADDCHAINTOSTORE, 
	SEXP RETURNDATAFRAME, SEXP RETURNDEPS, 
	SEXP RETURNCHAINS, SEXP RETURNLOGLIK, SEXP ONLYLOGLIK);


SEXP mlChainsThreaded(SEXP DERIV, SEXP DATAPTR, SEXP MODELPTR,
	SEXP EFFECTSLIST, SEXP THETA, SEXP CALLGRID, SEXP NRUNMH, SEXP NSIMS,
	SEXP NCHAINS, SEXP THREADS, SEXP INIT, SEXP RETURNDEPS);

/**
 * Bayesian estimation (multi_siena): MH steps and log likelihoods for all
 * groups and periods in one call (see siena07models.cpp).
 */
SEXP bayesChainSteps(SEXP DATAPTR, SEXP MODELPTR, SEXP EFFECTSLIST,
	SEXP THETAMAT, SEXP CALLGRID, SEXP NRUNMH, SEXP THREADS, SEXP MEMBER);

SEXP bayesLoglik(SEXP DATAPTR, SEXP MODELPTR, SEXP EFFECTSLIST,
	SEXP THETAMAT, SEXP CALLGRID, SEXP THREADS, SEXP MEMBER);

SEXP bayesCopyChains(SEXP DATAPTR, SEXP MODELPTR, SEXP CALLGRID, SEXP NCOPIES);

SEXP clearStoredChains(SEXP MODELPTR, SEXP KEEP, SEXP GROUPPERIOD);

SEXP getChainProbabilities(SEXP DATAPTR, SEXP MODELPTR,
	SEXP GROUP, SEXP PERIOD, SEXP INDEX, SEXP EFFECTSLIST, SEXP THETA,
	SEXP GETSCORES);

SEXP checkEffectContributions(SEXP DATAPTR, SEXP MODELPTR, SEXP EFFECTSLIST,
	SEXP THETA, SEXP PERIOD, SEXP NEGO, SEXP NTOGGLE);

} // extern "C"

#endif /*SIENA07MODELS_H_*/
