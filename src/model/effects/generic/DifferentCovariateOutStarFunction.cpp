/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: DifferentCovariateOutStarFunction.cpp
 *
 * Description: This file contains the implementation of the class
 * DifferentCovariateOutStarFunction.
 *****************************************************************************/

#include <cmath>
#include "DifferentCovariateOutStarFunction.h"
#include "NetworkAlterFunction.h"
#include "network/Network.h"
#include "network/IncidentTieIterator.h"
#include "utils/Utils.h"

using namespace std;

namespace siena
{

/**
 * Constructor.
 * @param[in] networkName the name of the network variable this function is
 * associated with
 * @param[in] covariateName the name of the covariate this function is
 * associated with
 * @param[in] excludeMissing whether to exclude missing values
 */

DifferentCovariateOutStarFunction::DifferentCovariateOutStarFunction(
	string networkName, string covariateName, bool excludeMissing, bool bothDifferent) :
	CovariateNetworkAlterFunction(networkName, covariateName)
{
	this->lexcludeMissing = excludeMissing;
	this->lnotBothDifferent = !bothDifferent;
}

/**
 * Initializes this function.
 * @param[in] pData the observed data
 * @param[in] pState the current state of the dependent variables
 * @param[in] period the period of interest
 * @param[in] pCache the cache object to be used to speed up calculations
 */
void DifferentCovariateOutStarFunction::initialize(const Data * pData,
	State * pState,
	int period,
	Cache * pCache)
{
	CovariateNetworkAlterFunction::initialize(pData, pState, period, pCache);
}


/**
 * Returns the value of this function for the given alter. It is assumed
 * that the function has been initialized before and pre-processed with
 * respect to a certain ego.
 */
double DifferentCovariateOutStarFunction::value(int alter) const
{
	int statistic = 0;
	if  (!(this->lexcludeMissing && this->missing(alter)))
	{
		const Network * pNetwork = this->pNetwork();
		// Iterate over incoming ties in network W
		for (IncidentTieIterator iter =
				pNetwork->inTies(this->ego());
			iter.valid();
			iter.next())
			{
				// Get the sender of the incoming tie.
				int h = iter.actor();
				// in-2-stars:
				if (!(this->lexcludeMissing && this->missing(h)))
					{
					if ((fabs(this->CovariateNetworkAlterFunction::covvalue(h)
				- this->CovariateNetworkAlterFunction::covvalue(this->ego()))
									> EPSILON) &&
						((lnotBothDifferent) || (fabs(this->CovariateNetworkAlterFunction::covvalue(h)
				- this->CovariateNetworkAlterFunction::covvalue(alter))
									> EPSILON)) &&
					(pNetwork->tieValue(alter, h) >= 1))
						{
							statistic++ ;
						}
					}
			}
	}
	return statistic;
}

/**
 * Batched values. If lnotBothDifferent, the condition on h does not involve
 * the alter, and the alters with a tie to h are counted in one pass over the
 * ego's ties (integer counts, same values as value()); otherwise value() is
 * used per alter.
 */
void DifferentCovariateOutStarFunction::values(const int * alters, int count, double * out) const
{
	if (!this->lnotBothDifferent)
	{
		for (int k = 0; k < count; k++)
		{
			out[k] = this->value(alters[k]);
		}
		return;
	}
	if (count <= 0)
	{
		return;
	}
	const Network * pNetwork = this->pNetwork();
	int size = pNetwork->n() > pNetwork->m() ? pNetwork->n() : pNetwork->m();
	this->lcount.assign(size, 0);
	double egoValue = this->CovariateNetworkAlterFunction::covvalue(this->ego());
	for (IncidentTieIterator iter = pNetwork->inTies(this->ego());
		iter.valid();
		iter.next())
	{
		int h = iter.actor();
		if (!(this->lexcludeMissing && this->missing(h)))
		{
			if (fabs(this->CovariateNetworkAlterFunction::covvalue(h) - egoValue)
				> EPSILON)
			{
				for (IncidentTieIterator iterH = pNetwork->inTies(h);
					iterH.valid();
					iterH.next())
				{
					if (iterH.value() >= 1)
					{
						this->lcount[iterH.actor()]++;
					}
				}
			}
		}
	}
	for (int k = 0; k < count; k++)
	{
		int alter = alters[k];
		int statistic = 0;
		if (!(this->lexcludeMissing && this->missing(alter)))
		{
			statistic = this->lcount[alter];
		}
		out[k] = statistic;
	}
}

}
