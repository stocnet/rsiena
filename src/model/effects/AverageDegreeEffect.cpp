/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: AverageDegreeEffect.cpp
 *
 * Description: This file contains the implementation of the
 * AverageDegreeEffect class.
 *****************************************************************************/

#include "AverageDegreeEffect.h"
#include "network/OneModeNetwork.h"
#include "data/NetworkLongitudinalData.h"
#include "model/variables/NetworkVariable.h"
#include "model/EffectInfo.h"
#include "data/Data.h"

namespace siena
{

/**
 * Constructor.
 */
AverageDegreeEffect::AverageDegreeEffect(
	const EffectInfo * pEffectInfo): NetworkEffect(pEffectInfo)
{
	this->lcentering = pEffectInfo->internalEffectParameter();
}

/**
 * Initializes this function.
 * @param[in] pData the observed data
 * @param[in] pState the current state of the dependent variables
 * @param[in] period the period of interest
 * @param[in] pCache the cache object to be used to speed up calculations
 */
void AverageDegreeEffect::initialize(const Data * pData,
	State * pState,
	int period,
	Cache * pCache)
{
	NetworkEffect::initialize(pData, pState, period, pCache);
}



/**
 * Calculates the contribution of a tie flip to the given actor:
 * s_i(x with tie i->alter) - s_i(x without it), for the statistic
 * s_i = x_{i+} (x_{++}/n - c). With T = x_{++} and d = x_{i+} in the
 * network without the tie, this is (d+1)((T+1)/n - c) - d(T/n - c)
 * = (T + d + 1)/n - c. In terms of the current network this is
 * (T + d + 1)/n - c if the tie is absent and (T + d - 1)/n - c if present.
 * (Up to RSiena 1.6.14 the code added +-2/n with integer division, i.e. 0.)
 */
double AverageDegreeEffect::calculateContribution(int alter) const
{
	const Network * pNetwork = this->pNetwork();
	double total = 0;
	for (int j = 0; j < pNetwork->n(); j++)
	{
		total = total + pNetwork->outDegree(j);
	}
	double sum = total + pNetwork->outDegree(this->ego());
	if (this->outTieExists(alter))
	{
		sum = sum - 1;
	}
	else
	{
		sum = sum + 1;
	}
	return sum / pNetwork->n() - this->lcentering;
}

/**
 * The contribution of ego to the statistic.
 */
double AverageDegreeEffect::egoStatistic(int ego, const Network * pNetwork)
{
	double totDegree = 0;
	for (int j = 0; j < pNetwork->n(); j++)
	{
		totDegree = totDegree + pNetwork->outDegree(j);
	}
	return pNetwork->outDegree(this->ego())*
			((totDegree/pNetwork->n()) - this->lcentering);
}

/**
 * Batched contributions: the total out-degree is summed once per batch
 * (same values as calculateContribution).
 */
void AverageDegreeEffect::calculateContributions(const int * alters,
	int count, double * out) const
{
	if (count <= 0)
	{
		return;
	}
	const Network * pNetwork = this->pNetwork();
	double total = 0;
	for (int j = 0; j < pNetwork->n(); j++)
	{
		total = total + pNetwork->outDegree(j);
	}
	double base = total + pNetwork->outDegree(this->ego());
	for (int k = 0; k < count; k++)
	{
		double sum = base;
		if (this->outTieExists(alters[k]))
		{
			sum = sum - 1;
		}
		else
		{
			sum = sum + 1;
		}
		out[k] = sum / pNetwork->n() - this->lcentering;
	}
}
}
