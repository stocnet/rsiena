/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: CatCovariateDependentNetworkEffect.cpp
 *
 * Description: This file contains the implementation of the
 * CovariateDependentNetworkEffect class.
 *****************************************************************************/

#include <cmath>
#include <stdexcept>
#include "CatCovariateDependentNetworkEffect.h"
#include "model/State.h"
#include "model/EffectInfo.h"
#include "model/EpochSimulation.h"
#include "network/Network.h"


#include <algorithm>

using namespace std;

namespace siena
{

/**
 * Constructor.
 */
CatCovariateDependentNetworkEffect::CatCovariateDependentNetworkEffect(
		const EffectInfo * pEffectInfo) :
		CovariateDependentNetworkEffect(pEffectInfo), //
		lSimulatedOffset(0) {
	this->lpCovariateNumbers = 0;
}

/**
 * Constructor.
 *
 * @param pEffectInfo The effect info.
 * in addition, for gmom:
 * @param simulatedState If `true` the value(), missing() and actor_similarity()
 *        functions uses the simulated state, if any or the value at the end
 *        of the period.
 */
CatCovariateDependentNetworkEffect::CatCovariateDependentNetworkEffect(
		const EffectInfo * pEffectInfo, bool simulatedState) :
		CovariateDependentNetworkEffect(pEffectInfo), //
		lSimulatedOffset(simulatedState ? 1 : 0) {
	this->lpCovariateNumbers = 0;
}

/**
 * Destructor.
 */
CatCovariateDependentNetworkEffect::~CatCovariateDependentNetworkEffect()
{
	delete[] this->lpCovariateNumbers;
	this->lpCovariateNumbers = 0;
}

/**
 * Initializes this effect.
 * @param[in] pData the observed data
 * @param[in] pState the state of the dependent variables at the beginning of the period
 * @param[in] period the period of interest
 * @param[in] pCache the cache object to be used to speed up calculations
 */
void CatCovariateDependentNetworkEffect::initialize(const Data * pData,
	State * pState,
	int period,
	Cache * pCache)
{
	CovariateDependentNetworkEffect::initialize(pData, pState, period, pCache);
	this->countCategories(this->covarN());
}


/**
 * Initializes this effect.
 * @param[in] pData the observed data
 * @param[in] pState the state of the dependent variables at the beginning of the period
 * @param[in] pSimulatedState the current simulated state of the dependent variables
 * @param[in] period the period of interest
 * @param[in] pCache the cache object to be used to speed up calculations
 */
void CatCovariateDependentNetworkEffect::initialize(const Data* pData,
		State* pState, State* pSimulatedState, int period, Cache* pCache) {
	CovariateDependentNetworkEffect::initialize(pData, pState, pSimulatedState, period, pCache);
	this->countCategories(this->pNetwork()->m());
}


/**
 * Counts the actors 0, ..., n - 1 per category. The categories are the
 * values 1, ..., 20 of the uncentered covariate, rounded to integers;
 * smaller values (0, negative) are not categories. (The stored, possibly
 * centered values were used before, and a negative minimum stopped the
 * estimation.)
 */
void CatCovariateDependentNetworkEffect::countCategories(int n)
{
	int covMax = 0;
	for (int i = 0; i < n; i++)
	{
		covMax = std::max(covMax, this->covariateIntValue(i));
	}
	if (covMax > 20)
	{
		throw logic_error("CatCovariateDependentNetworkEffect: covariate has a maximum which is too large");
	}
	this->lcategoryLimit = covMax + 1;
	// initialize runs for every period: delete the array of the last one
	// (it leaked)
	delete[] this->lpCovariateNumbers;
	this->lpCovariateNumbers = new int[this->lcategoryLimit] {};
	for (int i = 0; i < n; i++)
	{
		int a = this->covariateIntValue(i);
		if (a >= 1)
		{
			this->lpCovariateNumbers[a]++;
		}
	}
}


/**
 * Returns the uncentered covariate value for the given actor, rounded to
 * integer.
 */
int CatCovariateDependentNetworkEffect::covariateIntValue(int i) const
{
	return int(round(this->uncenteredValue(i)));
}


/**
 * Returns the numbers of nodes with rounded value a for the covariate.
 */
int CatCovariateDependentNetworkEffect::numberCovariateTies(int a) const
{
	return lpCovariateNumbers[a];
}


}
