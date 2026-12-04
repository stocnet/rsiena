/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: SameCovariateTwoPathFunction.cpp
 *
 * Description: This file contains the implementation of the class
 * SameCovariateTwoPathFunction.
 *****************************************************************************/

#include <cmath>
#include "SameCovariateTwoPathFunction.h"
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

SameCovariateTwoPathFunction::SameCovariateTwoPathFunction(
	string networkName, string covariateName, bool same, bool excludeMissing) :
	CovariateNetworkAlterFunction(networkName, covariateName)
{
	this->lsame = same;
	this->lexcludeMissing = excludeMissing;
}

/**
 * Initializes this function.
 * @param[in] pData the observed data
 * @param[in] pState the current state of the dependent variables
 * @param[in] period the period of interest
 * @param[in] pCache the cache object to be used to speed up calculations
 */
void SameCovariateTwoPathFunction::initialize(const Data * pData,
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
double SameCovariateTwoPathFunction::value(int alter) const
{
	int statistic = 0;
	if  (!(this->lexcludeMissing && this->missing(alter)))
	{
		const Network * pNetwork = this->pNetwork();
		// Iterate over outgoing ties in network W 
		for (IncidentTieIterator iter =
				pNetwork->outTies(this->ego());
			iter.valid();
			iter.next())
			{
				// Get the receiver of the outgoing tie.
				int h = iter.actor();
				// 2-paths:
				if (this->lsame)
				{
					if (!(this->lexcludeMissing && this->missing(h)))
					{
						if ((fabs(this->CovariateNetworkAlterFunction::covvalue(h) -
							 this->CovariateNetworkAlterFunction::covvalue(this->ego()))
									< EPSILON) &&
							(pNetwork->tieValue(h, alter) >= 1))
							{
								statistic++ ;
							}
						}
				}
				else
				{
					if (!(this->lexcludeMissing && this->missing(h)))
					{
						if ((fabs(this->CovariateNetworkAlterFunction::covvalue(h) -
							 this->CovariateNetworkAlterFunction::covvalue(this->ego()))
									>= EPSILON) &&
							(pNetwork->tieValue(h, alter) >= 1))
							{
								statistic++ ;
							}
						}
				}
			}
	}
	return statistic;
}

/**
 * Batched values: for every ego tie h that satisfies the condition, the
 * alters with the required tie to h are counted in one pass (integer
 * counts, so the same values as value()).
 */
void SameCovariateTwoPathFunction::values(const int * alters, int count, double * out) const
{
	if (count <= 0)
	{
		return;
	}
	const Network * pNetwork = this->pNetwork();
	int size = pNetwork->n() > pNetwork->m() ? pNetwork->n() : pNetwork->m();
	this->lcount.assign(size, 0);
	double egoValue = this->CovariateNetworkAlterFunction::covvalue(this->ego());
	for (IncidentTieIterator iter = pNetwork->outTies(this->ego());
		iter.valid();
		iter.next())
	{
		int h = iter.actor();
		if (!(this->lexcludeMissing && this->missing(h)))
		{
			double diff = fabs(this->CovariateNetworkAlterFunction::covvalue(h) - egoValue);
			if (this->lsame ? (diff < EPSILON) : (diff >= EPSILON))
			{
				for (IncidentTieIterator iterH = pNetwork->outTies(h);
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
