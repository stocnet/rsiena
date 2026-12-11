/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: DoubleCovariateCatFunction.cpp
 *
 * Description: This file contains the implementation of the class
 * DoubleCovariateCatFunction.
 *****************************************************************************/

#include "DoubleCovariateCatFunction.h"
#include <cmath> /* round, sqrt */
#include "utils/Utils.h"
#include "network/Network.h"
#include "network/IncidentTieIterator.h"
#include "network/TieIterator.h"
#include "model/State.h"


using namespace std;

namespace siena
{

/**
 * Creates a new predicate.
 */
DoubleCovariateCatFunction::DoubleCovariateCatFunction(std::string covariateName1,
				std::string covariateName2,
				std::string networkName, double parameter, bool excludeMissing,
				bool byTies):
			DoubleCovariateFunction(covariateName1, covariateName2)
{
	this->lpNetwork = 0;
	this->lnetworkName = networkName;
	this->lroot = (parameter == 2)||(parameter == 4);
	this->laverage = (parameter >= 3);
	this->lexcludeMissing = excludeMissing;
	this->lbyTies = byTies;
	this->lpNumberTieValues = 0;
	this->lpFirstCovariateNumbers = 0;
	this->lpSecondCovariateNumbers = 0;
}


/**
 * Initializes this predicate.
 * @param[in] pData the observed data
 * @param[in] pState the current state of the dependent variables
 * @param[in] period the period of interest
 * @param[in] pCache the cache object to be used to speed up calculations
 */
void DoubleCovariateCatFunction::initialize(const Data * pData,
	State * pState,
	int period,
	Cache * pCache)
{
	DoubleCovariateFunction::initialize(pData, pState, period, pCache);
	this->lpNetwork = pState->pNetwork(this->lnetworkName);
// see inline methods in DoubleCovariateCatFunction.h
	int firstMin = int(round(this->firstCovariateMinimum()));
	int firstMax = int(round(this->firstCovariateMaximum()));
	int secondMin = int(round(this->secondCovariateMinimum()));
	this->lSecondMax = int(round(this->secondCovariateMaximum()));
	if (firstMin < 0)
	{
		throw logic_error("sameXsameV: minimum of first covariate is negative");
	}
	if (secondMin < 0)
	{
		throw logic_error("sameXsameV: minimum of second covariate is negative");
	}
	if (firstMax > 20)
	{
		throw logic_error("sameXsameV: first covariate has a maximum which is too large");
	}
	if (this->lSecondMax > 20)
	{
		throw logic_error("sameXsameV: second covariate has a maximum which is too large");
	}
	firstMax++;
	this->lSecondMax++;
	// initialize runs for every period: delete the array(s) of the last one
	// (they leaked)
	delete[] this->lpNumberTieValues;
	delete[] this->lpFirstCovariateNumbers;
	delete[] this->lpSecondCovariateNumbers;
	this->lpNumberTieValues = new int[this->lSecondMax] {};
	this->lpFirstCovariateNumbers = new int[firstMax] {};
	this->lpSecondCovariateNumbers = new int[this->lSecondMax] {};
	for (int i = 0; i < this->firstCovariateN(); i++)
	{
		this->lpFirstCovariateNumbers[this->firstCovariateIntValue(i)]++;
	}
	for (int i = 0; i < this->secondCovariateN(); i++)
	{
		this->lpSecondCovariateNumbers[this->secondCovariateIntValue(i)]++;
	}

	// the kept counts per category of the first covariate
	this->lkeptCounts.assign(firstMax,
		std::vector<int>(this->lSecondMax, 0));
	this->lkeptValid.assign(firstMax, false);
	this->lpKeptNetwork = 0;
	this->lkeptCount = 0;
}

/**
 * Deallocates this function.
 */
DoubleCovariateCatFunction::~DoubleCovariateCatFunction()
{
	delete[] this->lpSecondCovariateNumbers;
	this->lpSecondCovariateNumbers = 0;
	delete[] this->lpFirstCovariateNumbers;
	this->lpFirstCovariateNumbers = 0;
	delete[] this->lpNumberTieValues;
	this->lpNumberTieValues = 0;
}

/**
 * Counts, for each value b of the second covariate, the ties from actors
 * with first covariate value category to actors with second covariate
 * value b (only observed values if missings are excluded).
 */
void DoubleCovariateCatFunction::countTies(int category, int * counts) const
{
	for (int b = 0; b < this->lSecondMax; b++)
	{
		counts[b] = 0;
	}
	if (this->lbyTies) // iterate by ties
	{
		for (TieIterator iter = this->pNetwork()->ties();
			iter.valid(); iter.next())
		{
			int i = iter.ego();
			int h = iter.alter();
			// i needs to have the same covariate value as ego:
			if (!(this->lexcludeMissing &&
					(this->firstMissing(i) || this->secondMissing(h))) &&
				(this->firstCovariateIntValue(i) == category))
			{
				counts[this->secondCovariateIntValue(h)]++;
			}
		}
	}
	else // iterate by nodes and outTies
	{
		for (int i = 0; i < this->firstCovariateN(); i++)
		{
			// i needs to have the same covariate value as ego:
			if (!(this->lexcludeMissing && this->firstMissing(i)) &&
				(this->firstCovariateIntValue(i) == category))
			{
				for (IncidentTieIterator iter =	this->pNetwork()->outTies(i);
					iter.valid();
					iter.next())
				{
					// Get the receiver of the outgoing tie.
					int h = iter.actor();
					if (!(this->lexcludeMissing && this->secondMissing(h)))
					{
						counts[this->secondCovariateIntValue(h)]++;
					}
				}
			}
		}
	}
}

/**
 * Does the necessary preprocessing work for calculating the alter
 * function for a specific ego. This method must be invoked before
 * calling DoubleCovariateCatFunction::value(...).
 * The counts depend only on the ego's category of the first covariate; for
 * constant and changing covariates they are kept per category while the
 * network does not change, and after a single tie change only the category
 * of its sender is counted again (the counts are integers, so the values
 * are identical to counting for every ego, as was done before).
 */
void DoubleCovariateCatFunction::preprocessEgo(int ego)
{
	DoubleCovariateFunction::preprocessEgo(ego);
	if (this->lexcludeMissing && this->firstMissing(ego))
	{
		for (int b = 0; b < this->lSecondMax; b++)
		{
			this->lpNumberTieValues[b] = 0;
		}
		return;
	}
	int category = this->firstCovariateIntValue(ego);
	if (!this->covariatesFixed())
	{
		// a behavior variable: its values change during the simulation
		this->countTies(category, this->lpNumberTieValues);
		return;
	}

	const Network * pNetwork = this->pNetwork();
	int count = pNetwork->modificationCount();
	if (this->lpKeptNetwork != pNetwork || count != this->lkeptCount)
	{
		if (this->lpKeptNetwork == pNetwork &&
			count == this->lkeptCount + 1 && pNetwork->lastChangeSender() >= 0)
		{
			int sender = pNetwork->lastChangeSender();
			this->lkeptValid[this->firstCovariateIntValue(sender)] = false;
		}
		else
		{
			this->lkeptValid.assign(this->lkeptValid.size(), false);
		}
		this->lpKeptNetwork = pNetwork;
		this->lkeptCount = count;
	}
	std::vector<int> & kept = this->lkeptCounts[category];
	if (!this->lkeptValid[category])
	{
		this->countTies(category, kept.data());
		this->lkeptValid[category] = true;
	}
	for (int b = 0; b < this->lSecondMax; b++)
	{
		this->lpNumberTieValues[b] = kept[b];
	}
}

/**
 * Returns the number of actors with value a on the first covariate.
 */
int DoubleCovariateCatFunction::firstCovariateNumbers(int a) const
{
	return lpFirstCovariateNumbers[a];
}

/**
 * Returns the number of actors with value b on the second covariate.
 */
int DoubleCovariateCatFunction::secondCovariateNumbers(int b) const
{
	return lpSecondCovariateNumbers[b];
}

/**
 * Returns the number of ties from actors with the ego's value on the first
 * covariate to actors with value b on the second covariate.
 */
int DoubleCovariateCatFunction::numberCovariateTies(int b) const
{
	return this->lpNumberTieValues[b];
}

/**
 * Returns the value of this function for the given alter. It is assumed
 * that the function has been initialized before and pre-processed with
 * respect to a certain ego.
 */
double DoubleCovariateCatFunction::value(int alter) const
{
	double value = 0;
	if ((this->firstCovariateIntValue(this->ego()) >= 1) &&
			(this->secondCovariateIntValue(alter) >= 1))
	{
		value = numberCovariateTies(this->secondCovariateIntValue(alter));
		if (this->laverage)
		{
			// the ego and the alter are in the counts (for a behavior variable,
			// those at the start of the period)
			value /= (this->firstCovariateNumbers(this->firstCovariateIntValue(this->ego())) *
					this->secondCovariateNumbers(this->secondCovariateIntValue(alter)));
		}
		if (this->lroot)
		{
			value = sqrt(value);
		}
	}
	return value;
}

}
