/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: AverageGroupEffect.h
 *
 * Description: This file contains the definition of the
 * AverageGroupEffect class.
 *****************************************************************************/

#ifndef AVERAGEGROUPEFFECT_H_
#define AVERAGEGROUPEFFECT_H_

#include "BehaviorEffect.h"

namespace siena
{

/**
 * Average of the statistic z_j for the group.
 */
class AverageGroupEffect : public BehaviorEffect
{
public:
	AverageGroupEffect(const EffectInfo * pEffectInfo, bool divide, bool nc, bool ego);

	using BehaviorEffect::initialize;
	virtual void initialize(const Data * pData,
		State * pState,
		int period,
		Cache * pCache);

	virtual double calculateChangeContribution(int actor,
		int difference);
	virtual double egoStatistic(int ego, double * currentValues);
	virtual double egoEndowmentStatistic(int ego, const int * difference,
		double * currentValues);

private:
	// groupsize is the number of actors in the group, potentially excluding ego
	int lgroupSize {};
	// lcentermean = whether to center about the general mean
	bool lcenterMean {};
	// if not lcenter, centering is about the following value
	double lcenteringValue {};
	// divide indicates whether there will be division by the number of actors
	bool ldivide {};
	// nc indicates whether the behavior variable should be non centered
	bool lnc {};
	// ego indicates whether ego should be included in the group statistic
	bool lego {};
};

}

#endif /*AVERAGEGROUPEFFECT_H_*/
