/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: CovariateDegreeFunction.cpp
 *
 * Description: This file contains the implementation of the class
 * CovariateDegreeFunction.
 *****************************************************************************/

#include <cmath>
#include "CovariateDegreeFunction.h"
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

CovariateDegreeFunction::CovariateDegreeFunction(
	string networkName, string covariateName, bool excludeMissing,
						bool incoming, bool forEgo, bool sqrtVersion):
	CovariateNetworkAlterFunction(networkName, covariateName)
{
	this->lexcludeMissing = excludeMissing;
	this->lincoming = incoming;
	this->lforEgo = forEgo;
	this->lsqrtVersion = sqrtVersion;
}

/**
 * Initializes this function.
 * @param[in] pData the observed data
 * @param[in] pState the current state of the dependent variables
 * @param[in] period the period of interest
 * @param[in] pCache the cache object to be used to speed up calculations
 */
void CovariateDegreeFunction::initialize(const Data * pData,
	State * pState,
	int period,
	Cache * pCache)
{
	CovariateNetworkAlterFunction::initialize(pData, pState, period, pCache);
	this->lsumsValid = false;
	this->lsumsNetwork = 0;
}


/**
 * Returns the value of this function for the given alter. It is assumed
 * that the function has been initialized before and pre-processed with
 * respect to a certain ego.
 */
double CovariateDegreeFunction::value(int alter) const
{
	double statistic = 0;
	if  (!(this->lexcludeMissing && this->missing(alter)))
	{
		const Network * pNetwork = this->pNetwork();
		IncidentTieIterator iter;
		if (lincoming)
		{
			if (lforEgo)
			{
				iter = pNetwork->inTies(this->ego());
			}
			else
			{
				iter = pNetwork->inTies(alter);
			}
		}
		else
		{
			if (lforEgo)
			{
				iter = pNetwork->outTies(this->ego());
			}
			else
			{
				iter = pNetwork->outTies(alter);
			}
		}
		// iterate over ties in network W
		while (iter.valid())
			{
				// Get the actor at the other end of the tie.
				int h = iter.actor();
				if (!(this->lexcludeMissing && this->missing(h)))
					{
		statistic = statistic + this->CovariateNetworkAlterFunction::covvalue(h);
					}
			iter.next();
			}
		if (lsqrtVersion)
		{
			if (statistic < 0)
			{
throw logic_error("param. 2 for mixed degree effect: only for covariate >= 0.");
			}
			statistic = sqrt(statistic);
		}
	}
	return statistic;
}

/**
 * The sum of the covariate over the ties of the given actor (incoming or
 * outgoing ties), as in value() for the alter versions.
 */
double CovariateDegreeFunction::tieSum(int actor) const
{
	double statistic = 0;
	const Network * pNetwork = this->pNetwork();
	IncidentTieIterator iter;
	if (lincoming)
	{
		iter = pNetwork->inTies(actor);
	}
	else
	{
		iter = pNetwork->outTies(actor);
	}
	while (iter.valid())
	{
		int h = iter.actor();
		if (!(this->lexcludeMissing && this->missing(h)))
		{
			statistic = statistic + this->CovariateNetworkAlterFunction::covvalue(h);
		}
		iter.next();
	}
	return statistic;
}

/**
 * Brings ltieSums up to date with the current network: nothing to do if
 * the network did not change, one sum after a single tie change, all sums
 * otherwise.
 */
void CovariateDegreeFunction::updateTieSums() const
{
	const Network * pNetwork = this->pNetwork();
	int count = pNetwork->modificationCount();
	int size = lincoming ? pNetwork->m() : pNetwork->n();
	if (this->lsumsValid && this->lsumsNetwork == pNetwork &&
		static_cast<int>(this->ltieSums.size()) == size)
	{
		if (count == this->lsumsCount)
		{
			return;
		}
		if (count == this->lsumsCount + 1 && pNetwork->lastChangeSender() >= 0)
		{
			int actor = lincoming ? pNetwork->lastChangeReceiver() :
				pNetwork->lastChangeSender();
			this->ltieSums[actor] = this->tieSum(actor);
			this->lsumsCount = count;
			return;
		}
	}
	this->ltieSums.resize(size);
	for (int actor = 0; actor < size; actor++)
	{
		this->ltieSums[actor] = this->tieSum(actor);
	}
	this->lsumsNetwork = pNetwork;
	this->lsumsCount = count;
	this->lsumsValid = true;
}

/**
 * Batched values, the same as value() per alter:
 * - ego versions (inActX, outActX): the ego's sum is computed once;
 * - alter versions (inPopX, outPopX) with a fixed covariate: the kept sums.
 */
void CovariateDegreeFunction::values(const int * alters, int count,
	double * out) const
{
	if (this->lforEgo)
	{
		bool done = false;
		double egoValue = 0;
		for (int k = 0; k < count; k++)
		{
			if (this->lexcludeMissing && this->missing(alters[k]))
			{
				out[k] = 0;
			}
			else
			{
				if (!done)
				{
					egoValue = this->value(alters[k]);
					done = true;
				}
				out[k] = egoValue;
			}
		}
		return;
	}
	if (!this->covariateFixed())
	{
		// behavior variable as covariate: its values change during the
		// simulation, so the sums are not kept
		for (int k = 0; k < count; k++)
		{
			out[k] = this->value(alters[k]);
		}
		return;
	}
	if (count > 0)
	{
		this->updateTieSums();
	}
	for (int k = 0; k < count; k++)
	{
		int alter = alters[k];
		double statistic = 0;
		if (!(this->lexcludeMissing && this->missing(alter)))
		{
			statistic = this->ltieSums[alter];
			if (lsqrtVersion)
			{
				if (statistic < 0)
				{
throw logic_error("param. 2 for mixed degree effect: only for covariate >= 0.");
				}
				statistic = sqrt(statistic);
			}
		}
		out[k] = statistic;
	}
}
}
