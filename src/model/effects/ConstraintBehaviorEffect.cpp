/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: ConstraintBehaviorEffect.cpp
 *
 * Description: This file contains the implementation of the class
 * ConstraintBehaviorEffect.
 *****************************************************************************/

#include "ConstraintBehaviorEffect.h"
#include "data/Data.h"
#include "data/NetworkLongitudinalData.h"
#include "model/EffectInfo.h"
#include "network/Network.h"

namespace siena
{

/**
 * Constructor.
 */
ConstraintBehaviorEffect::ConstraintBehaviorEffect(
	const EffectInfo * pEffectInfo) :
		NetworkDependentBehaviorEffect(pEffectInfo)
{
}

/**
 * Initializes this effect, and computes the mean constraint over all
 * actors in all observed networks (0 for actors without contacts).
 */
void ConstraintBehaviorEffect::initialize(const Data * pData,
	State * pState, int period, Cache * pCache)
{
	NetworkDependentBehaviorEffect::initialize(pData, pState, period, pCache);
	this->lversion = BurtConstraint::checkedVersion(
		this->pEffectInfo()->internalEffectParameter());
	const NetworkLongitudinalData * pNetworkData =
		pData->pNetworkData(this->pEffectInfo()->interactionName1());
	double sum = 0;
	long count = 0;
	if (pNetworkData)
	{
		for (int obs = 0; obs < pData->observationCount(); obs++)
		{
			const Network * pObserved = pNetworkData->pNetworkLessMissing(obs);
			for (int i = 0; i < pObserved->n(); i++)
			{
				double c;
				if (this->lconstraint.calculate(pObserved, i, this->lversion, c))
				{
					sum += c;
				}
				count++;
			}
		}
	}
	this->lmean = (count > 0) ? sum / count : 0;
}

/**
 * c_i - cbar for actor i, with c_i = 0 for actors without contacts.
 */
double ConstraintBehaviorEffect::centeredConstraint(int i)
{
	double c = 0;
	this->lconstraint.calculate(this->pNetwork(), i, this->lversion, c);
	return c - this->lmean;
}

/**
 * The change in the statistic if the behavior of the actor changes by
 * difference.
 */
double ConstraintBehaviorEffect::calculateChangeContribution(int actor,
	int difference)
{
	return difference * this->centeredConstraint(actor);
}

/**
 * The statistic of the ego for the given behavior values.
 */
double ConstraintBehaviorEffect::egoStatistic(int ego, double * currentValues)
{
	return currentValues[ego] * this->centeredConstraint(ego);
}

/**
 * The endowment statistic of the ego (as for the indegree effect).
 */
double ConstraintBehaviorEffect::egoEndowmentStatistic(int ego,
	const int * difference, double * currentValues)
{
	double statistic = 0;
	if (difference[ego] > 0)
	{
		statistic -= difference[ego] * this->centeredConstraint(ego);
	}
	return statistic;
}

}