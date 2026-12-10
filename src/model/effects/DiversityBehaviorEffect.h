/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: DiversityBehaviorEffect.h
 *
 * Description: This file contains the declaration of the class
 * DiversityBehaviorEffect.
 *****************************************************************************/

#ifndef DIVERSITYBEHAVIOREFFECT_H_
#define DIVERSITYBEHAVIOREFFECT_H_

#include <vector>
#include "CovariateAndNetworkBehaviorEffect.h"

namespace siena
{

/**
 * Behavior effects of the diversity D_i of covariate V among the alters of
 * actor i in the network (see alterDiversity): s_i = z_i D_i, with D_i the
 * number of distinct values (divXAlt) or the variance (varXAlt).
 */
class DiversityBehaviorEffect : public CovariateAndNetworkBehaviorEffect
{
public:
	DiversityBehaviorEffect(const EffectInfo * pEffectInfo, bool count);

	virtual double calculateChangeContribution(int actor, int difference);
	virtual double egoStatistic(int ego, double * currentValues);
	virtual double egoEndowmentStatistic(int ego, const int * difference,
		double * currentValues);

private:
	double diversity(int i) const;

	bool lcount;
	mutable std::vector<double> lbuffer;
};

}

#endif /*DIVERSITYBEHAVIOREFFECT_H_*/