/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: CovariateTransitiveMediatedTripletsEffect.cpp
 *
 * Description: This file contains the implementation of the class
 * CovariateTransitiveMediatedTripletsEffect.
 *****************************************************************************/

#include "CovariateTransitiveMediatedTripletsEffect.h"
#include "network/Network.h"
#include "network/IncidentTieIterator.h"
#include "network/TwoStepPaths.h"

namespace siena
{

/**
 * Constructor.
 */
CovariateTransitiveMediatedTripletsEffect::
	CovariateTransitiveMediatedTripletsEffect(const EffectInfo * pEffectInfo) :
	CovariateDependentNetworkEffect(pEffectInfo)
{
}

/**
 * The sum of v_h over the actors h with ties h -> ego and h -> alter,
 * without the actors with a missing covariate if skipMissing.
 */
double CovariateTransitiveMediatedTripletsEffect::weightedOutStars(int alter,
	bool skipMissing) const
{
	const Network * pNetwork = this->pNetwork();
	double sum = 0;
	for (IncidentTieIterator iter = pNetwork->inTies(this->ego());
		iter.valid();
		iter.next())
	{
		int h = iter.actor();
		if (h != alter && iter.value() >= 1 &&
			pNetwork->tieValue(h, alter) >= 1 &&
			!(skipMissing && this->missing(h)))
		{
			sum = sum + this->value(h);
		}
	}
	return sum;
}

/**
 * Calculates the contribution of a tie flip to the given actor: the tie
 * i -> j occurs only in the terms of j, so the change is
 * sum_h x_hi x_hj v_h.
 */
double CovariateTransitiveMediatedTripletsEffect::calculateContribution(
	int alter) const
{
	return this->weightedOutStars(alter, false);
}

/**
 * The contribution of the tie from the implicit ego to the given alter
 * to the statistic; mediators with a missing covariate are left out.
 */
double CovariateTransitiveMediatedTripletsEffect::tieStatistic(int alter)
{
	return this->weightedOutStars(alter, true);
}

/**
 * Batched contributions: for the ego's in-ties h -> ego, v_h is added to
 * every j with a tie h -> j. For a given alter this adds the same terms in
 * the same order as calculateContribution (the term h = alter does not
 * occur: there are no loops h -> h).
 */
void CovariateTransitiveMediatedTripletsEffect::calculateContributions(
	const int * alters, int count, double * out) const
{
	if (count <= 0)
	{
		return;
	}
	const Network * pNetwork = this->pNetwork();
	this->lacc.resize(pNetwork->m());
	for (int k = 0; k < count; k++)
	{
		this->lacc[alters[k]] = 0;
	}
	addTwoStepPaths(pNetwork->inTies(this->ego()), pNetwork, true,
		[](int, int value) { return value >= 1; },
		[&](int h) { return this->value(h); }, this->lacc);
	for (int k = 0; k < count; k++)
	{
		out[k] = this->lacc[alters[k]];
	}
}

}