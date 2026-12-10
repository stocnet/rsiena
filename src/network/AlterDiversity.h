/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: AlterDiversity.h
 *
 * Description: The diversity of the values of a variable among the alters
 * (out-ties) of an actor: the number of distinct values, or their
 * variance.
 *****************************************************************************/

#ifndef ALTERDIVERSITY_H_
#define ALTERDIVERSITY_H_

#include <algorithm>
#include <vector>
#include "network/Network.h"
#include "network/IncidentTieIterator.h"

namespace siena
{

/**
 * The diversity D_a of the values of the alters r of actor a (ties a -> r
 * of value >= 1; in a symmetric network these are all ties of a), leaving
 * out the alters for which missing(r): if count, the number of distinct
 * values; else the variance (dividing by the number of alters; 0 for
 * fewer than two alters).
 * The tie forcedSender -> forcedReceiver (none if forcedSender < 0) is
 * taken as present or absent (forcedPresent); if symmetric, also the tie
 * forcedReceiver -> forcedSender.
 */
template <class Value, class Missing>
double alterDiversity(const Network * pNetwork, int a, bool count,
	int forcedSender, int forcedReceiver, bool forcedPresent, bool symmetric,
	Value value, Missing missing, std::vector<double> & rBuffer)
{
	rBuffer.clear();
	int forcedAlter = -1;
	if (forcedSender >= 0)
	{
		if (a == forcedSender)
		{
			forcedAlter = forcedReceiver;
		}
		else if (symmetric && a == forcedReceiver)
		{
			forcedAlter = forcedSender;
		}
	}
	for (IncidentTieIterator iter = pNetwork->outTies(a); iter.valid();
		iter.next())
	{
		int r = iter.actor();
		if (r == forcedAlter || r == a || iter.value() < 1 || missing(r))
		{
			continue;
		}
		rBuffer.push_back(value(r));
	}
	if (forcedAlter >= 0 && forcedPresent && forcedAlter != a &&
		!missing(forcedAlter))
	{
		rBuffer.push_back(value(forcedAlter));
	}
	int n = (int) rBuffer.size();
	if (count)
	{
		if (n <= 1)
		{
			return n;
		}
		std::sort(rBuffer.begin(), rBuffer.end());
		int distinct = 1;
		for (int k = 1; k < n; k++)
		{
			if (rBuffer[k] != rBuffer[k - 1])
			{
				distinct++;
			}
		}
		return distinct;
	}
	if (n <= 1)
	{
		return 0;
	}
	double mean = 0;
	for (double v : rBuffer)
	{
		mean += v;
	}
	mean /= n;
	double ss = 0;
	for (double v : rBuffer)
	{
		ss += (v - mean) * (v - mean);
	}
	return ss / n;
}

}

#endif /*ALTERDIVERSITY_H_*/