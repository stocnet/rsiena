/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: SameCovariateTransitiveTripletsEffect.cpp
 *
 * Description: This file contains the implementation of the class
 * SameCovariateTransitiveTripletsEffect.
 *****************************************************************************/

#include <cmath>
#include "SameCovariateTransitiveTripletsEffect.h"
#include "utils/Utils.h"
#include "network/Network.h"
#include "network/IncidentTieIterator.h"
#include "network/CommonNeighborIterator.h"
#include "network/OneModeNetwork.h"
#include "network/TieIterator.h"
#include "model/variables/NetworkVariable.h"
#include "model/tables/ConfigurationTable.h"

#include <cstdlib>

using namespace std;

namespace siena
{

/**
 * Constructor.
 */

SameCovariateTransitiveTripletsEffect::SameCovariateTransitiveTripletsEffect(
		const EffectInfo * pEffectInfo, bool same):
	CovariateDependentNetworkEffect(pEffectInfo)
{
	this->lsame = same;
}

bool SameCovariateTransitiveTripletsEffect::inequalityCondition(double a) const
{
	if (lsame)
	{
		return (fabs(a) < EPSILON);
	}
	else
	{
		return (fabs(a) >= EPSILON);
	}
}

/**
 * Calculates the contribution of a tie flip to the given actor.
 */
double SameCovariateTransitiveTripletsEffect::calculateContribution(
		int alter) const
{
	// If we are introducing a tie from the ego i to the alter j, then each
	// two-path from i to j with v_i = v_j contributes one unit;
	// in addition, each in-star i -> h <- j with v_i = v_h
	// also contributes one unit.
	// This number is not stored in a table and is calculated from scratch.

	int contribution1 = 0;
	const Network * pNetwork = this->pNetwork();

	if (this->inequalityCondition(this->value(alter) - this->value(this->ego())))
	{
		contribution1 = this->pTwoPathTable()->get(alter);
	}

	// The following probably can be done more efficiently
	// using CommonNeighborIterator.
	// Iterate over ego's outgoing ties
	for (IncidentTieIterator iter = pNetwork->outTies(this->ego());
			iter.valid();
			iter.next())
	{
		// Get the receiver of the outgoing tie.
		int h = iter.actor();
		if (this->inequalityCondition(this->value(h) - this->value(this->ego()))
				&& pNetwork->tieValue(alter, h) >= 1)
		{
			contribution1++ ;
		}
	}
	return contribution1;
}


/**
 * The contribution of the tie from the implicit ego to the given alter
 * to the statistic. It is assumed that preprocessEgo(ego) has been
 * called before.
 */
double SameCovariateTransitiveTripletsEffect::tieStatistic(int alter)
{

	double statistic = 0;

	if (!this->missing(this->ego()) && !this->missing(alter)
			&& this->inequalityCondition(this->value(alter) - this->value(this->ego())))
	{
		statistic = this->pTwoPathTable()->get(alter);
	}

	return statistic;
}

/**
 * Batched contributions: the number of in-stars ego -> h <- alter with the
 * condition on h is counted for all alters in one pass over the ego's
 * out-ties (integer counts, so the same values as calculateContribution).
 */
void SameCovariateTransitiveTripletsEffect::calculateContributions(
	const int * alters, int count, double * out) const
{
	if (count <= 0)
	{
		return;
	}
	const Network * pNetwork = this->pNetwork();
	this->lcount.assign(pNetwork->n(), 0);
	for (IncidentTieIterator iter = pNetwork->outTies(this->ego());
			iter.valid();
			iter.next())
	{
		int h = iter.actor();
		if (this->inequalityCondition(this->value(h) - this->value(this->ego())))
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
	for (int k = 0; k < count; k++)
	{
		int alter = alters[k];
		int contribution1 = 0;
		if (this->inequalityCondition(this->value(alter) - this->value(this->ego())))
		{
			contribution1 = this->pTwoPathTable()->get(alter);
		}
		contribution1 += this->lcount[alter];
		out[k] = contribution1;
	}
}

}
