/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: HomCovariateTransitiveTripletsEffect.cpp
 *
 * Description: This file contains the implementation of the class
 * HomCovariateTransitiveTripletsEffect.
 *****************************************************************************/
#include <cmath>

#include "HomCovariateTransitiveTripletsEffect.h"
#include "utils/Utils.h"
#include "network/Network.h"
#include "network/IncidentTieIterator.h"
#include "network/CommonNeighborIterator.h"
#include "network/OneModeNetwork.h"
#include "network/TieIterator.h"
#include "model/variables/NetworkVariable.h"
#include "model/tables/ConfigurationTable.h"

using namespace std;

namespace siena
{

/**
 * Constructor.
 */

HomCovariateTransitiveTripletsEffect::HomCovariateTransitiveTripletsEffect(
									const EffectInfo * pEffectInfo, bool reciprocal) :
	CovariateDependentNetworkEffect(pEffectInfo)
{
	{
		this->lreciprocal = reciprocal;
	}
}

/**
 * Calculates the contribution of a tie flip to the given actor.
 */
double HomCovariateTransitiveTripletsEffect::calculateContribution(
                                              int alter) const
{
	// If we are introducing a tie from the ego i to the alter j, then each
	// two-path from i to j via h with v_i = v_h = v_j contributes one unit;
   // in addition, each in-star i -> h <- j with v_i = v_j = v_h
   // also contributes one unit.
   // This number is not stored in a table and is calculated from scratch.

	int contribution1 = 0;
	const Network * pNetwork = this->pNetwork();

	// The following probably can be done more efficiently
	// using CommonNeighborIterator.
	// Iterate over ego's outgoing ties
	if (fabs(this->value(alter) - this->value(this->ego())) < EPSILON)
	{
		for (IncidentTieIterator iter = pNetwork->outTies(this->ego());
			iter.valid();
			iter.next())
			{
				// Get the receiver of the outgoing tie.
				int h = iter.actor();
				if (this->lreciprocal)  // homXTransRecTrip
				{
					if (fabs(  this->value(h) - this->value( this->ego()) ) < EPSILON)
					{
				// in 2-stars:
						if ( (pNetwork->tieValue(alter, h) >= 1) &&
								(pNetwork->tieValue(this->ego(), h) >= 1) )
				{
					contribution1++ ;
				}
					// 2-paths:
						if ( (pNetwork->tieValue(h, alter) >= 1) &&
								(pNetwork->tieValue(this->ego(), alter) >= 1) )
						{
							contribution1++ ;
			}
	}
				}
				else  // homXTransTrip
	{
					if (fabs(  this->value(h) - this->value( this->ego()) ) < EPSILON)
			{
					// in 2-stars:
						if (pNetwork->tieValue(alter, h) >= 1)
						{
							contribution1++ ;
						}
				// 2-paths:
						if (pNetwork->tieValue(h, alter) >= 1)
				{
					contribution1++ ;
				}
			}
	}
			}
	}
	return contribution1;
}


/**
 * The contribution of the tie from the implicit ego to the given alter
 * to the statistic. It is assumed that preprocessEgo(ego) has been
 * called before.
 */
double HomCovariateTransitiveTripletsEffect::tieStatistic(int alter)
{

	int statistic = 0;
	const Network * pNetwork = this->pNetwork();

	if ( (!this->missing(this->ego())) && (!this->missing(alter)) &&
			(fabs(this->value(alter) - this->value(this->ego())) < EPSILON) &&
			((!this->lreciprocal) ||
							(pNetwork->tieValue(alter, this->ego()) >= 1) ) )
	{
	// The following probably can be done more efficiently
	// using CommonNeighborIterator.
	// Iterate over ego's outgoing ties
		for (IncidentTieIterator iter = pNetwork->outTies(this->ego());
			iter.valid();
			iter.next())
			{
				// Get the receiver of the outgoing tie.
				int h = iter.actor();
				// 2-paths:
				if (fabs(this->value(h) - this->value(this->ego())) < EPSILON &&
				pNetwork->tieValue(h, alter) >= 1)
				{
					statistic++ ;
				}
			}
	}
	return statistic;
}

/**
 * Batched contributions: in-stars ego -> h <- alter and two-paths
 * ego -> h -> alter with v_h = v_ego are counted for all alters in one pass
 * over the ego's out-ties (integer counts, so the same values as
 * calculateContribution).
 */
void HomCovariateTransitiveTripletsEffect::calculateContributions(
	const int * alters, int count, double * out) const
{
	if (count <= 0)
	{
		return;
	}
	const Network * pNetwork = this->pNetwork();
	this->linStars.assign(pNetwork->n(), 0);
	this->ltwoPaths.assign(pNetwork->n(), 0);
	double egoValue = this->value(this->ego());
	for (IncidentTieIterator iter = pNetwork->outTies(this->ego());
		iter.valid();
		iter.next())
	{
		int h = iter.actor();
		if (!(fabs(this->value(h) - egoValue) < EPSILON))
		{
			continue;
		}
		// in 2-stars (homXTransRecTrip also needs ego -> h >= 1)
		if (!this->lreciprocal || iter.value() >= 1)
		{
			for (IncidentTieIterator iterH = pNetwork->inTies(h);
				iterH.valid();
				iterH.next())
			{
				if (iterH.value() >= 1)
				{
					this->linStars[iterH.actor()]++;
				}
			}
		}
		// 2-paths
		for (IncidentTieIterator iterH = pNetwork->outTies(h);
			iterH.valid();
			iterH.next())
		{
			if (iterH.value() >= 1)
			{
				this->ltwoPaths[iterH.actor()]++;
			}
		}
	}
	for (int k = 0; k < count; k++)
	{
		int alter = alters[k];
		int contribution1 = 0;
		if (fabs(this->value(alter) - egoValue) < EPSILON)
		{
			contribution1 = this->linStars[alter];
			if (!this->lreciprocal ||
				pNetwork->tieValue(this->ego(), alter) >= 1)
			{
				contribution1 += this->ltwoPaths[alter];
			}
		}
		out[k] = contribution1;
	}
}

}
