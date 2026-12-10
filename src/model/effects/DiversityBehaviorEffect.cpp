/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: DiversityBehaviorEffect.cpp
 *
 * Description: This file contains the implementation of the class
 * DiversityBehaviorEffect.
 *****************************************************************************/

#include "DiversityBehaviorEffect.h"
#include "network/Network.h"
#include "network/AlterDiversity.h"

namespace siena
{

/**
 * Constructor.
 */
DiversityBehaviorEffect::DiversityBehaviorEffect(
	const EffectInfo * pEffectInfo, bool count) :
	CovariateAndNetworkBehaviorEffect(pEffectInfo), lcount(count)
{
}

/**
 * D_i in the current network; alters with a missing covariate are left
 * out.
 */
double DiversityBehaviorEffect::diversity(int i) const
{
	int period = this->period();
	return alterDiversity(this->pNetwork(), i, this->lcount, -1, -1, false,
		false,
		[this](int r) { return this->covariateValue(r); },
		[this, period](int r) { return this->missingCovariate(r, period); },
		this->lbuffer);
}

/**
 * The change in the statistic if the behavior of the actor changes by
 * difference.
 */
double DiversityBehaviorEffect::calculateChangeContribution(int actor,
	int difference)
{
	return difference * this->diversity(actor);
}

/**
 * The statistic of the ego for the given behavior values.
 */
double DiversityBehaviorEffect::egoStatistic(int ego, double * currentValues)
{
	return currentValues[ego] * this->diversity(ego);
}

/**
 * The endowment statistic of the ego (as for the indegree effect).
 */
double DiversityBehaviorEffect::egoEndowmentStatistic(int ego,
	const int * difference, double * currentValues)
{
	double statistic = 0;
	if (difference[ego] > 0)
	{
		statistic -= difference[ego] * this->diversity(ego);
	}
	return statistic;
}

}