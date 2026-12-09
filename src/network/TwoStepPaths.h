/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: TwoStepPaths.h
 *
 * Description: Counting (or summing weights of) two-step paths
 * ego - h - j for all j at once, used by the batched effect contributions.
 *****************************************************************************/

#ifndef TWOSTEPPATHS_H_
#define TWOSTEPPATHS_H_

#include <vector>
#include "network/Network.h"
#include "network/IncidentTieIterator.h"

namespace siena
{

/**
 * For every tie of egoTies (the ego's out- or in-ties) to an actor h with
 * take(h, value of that tie), adds weight(h) to rAcc[j] for every actor j
 * with a tie of value >= 1 between h and j in pSecond: the out-ties of h if
 * secondOut, otherwise its in-ties.
 *
 * The terms are added in the order of the ego's ties and then of h's ties,
 * as rAcc[j] = rAcc[j] + w, which is the order of the loops this replaces,
 * so floating-point sums are unchanged. rAcc must be large enough for all j.
 */
template <class Take, class Weight, class T>
void addTwoStepPaths(IncidentTieIterator egoTies, const Network * pSecond,
	bool secondOut, Take take, Weight weight, std::vector<T> & rAcc)
{
	for (; egoTies.valid(); egoTies.next())
	{
		int h = egoTies.actor();
		if (!take(h, egoTies.value()))
		{
			continue;
		}
		T w = weight(h);
		for (IncidentTieIterator iterH =
				secondOut ? pSecond->outTies(h) : pSecond->inTies(h);
			iterH.valid();
			iterH.next())
		{
			if (iterH.value() >= 1)
			{
				rAcc[iterH.actor()] = rAcc[iterH.actor()] + w;
			}
		}
	}
}

/** Weight 1 for every path (counts). */
struct UnitWeight
{
	int operator()(int) const
	{
		return 1;
	}
};

}

#endif /*TWOSTEPPATHS_H_*/
