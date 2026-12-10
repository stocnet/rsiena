/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: ConstraintBehaviorEffect.h
 *
 * Description: This file contains the declaration of the class
 * ConstraintBehaviorEffect.
 *****************************************************************************/

#ifndef CONSTRAINTBEHAVIOREFFECT_H_
#define CONSTRAINTBEHAVIOREFFECT_H_

#include "NetworkDependentBehaviorEffect.h"
#include "network/BurtConstraint.h"

namespace siena
{

/**
 * Behavior effect of ego's constraint (constraint):
 * s_i = z_i (c_i - cbar), with c_i Burt's constraint of i in the network
 * (version = effect parameter, see BurtConstraint) and cbar the mean
 * constraint of all actors in the observed networks (all observations).
 * Actors without contacts have c_i = 0.
 */
class ConstraintBehaviorEffect : public NetworkDependentBehaviorEffect
{
public:
	ConstraintBehaviorEffect(const EffectInfo * pEffectInfo);

	virtual void initialize(const Data * pData, State * pState, int period,
		Cache * pCache);

	virtual double calculateChangeContribution(int actor, int difference);
	virtual double egoStatistic(int ego, double * currentValues);
	virtual double egoEndowmentStatistic(int ego, const int * difference,
		double * currentValues);

private:
	double centeredConstraint(int i);

	BurtConstraint lconstraint;
	int lversion {1};
	double lmean {0};
};

}

#endif /*CONSTRAINTBEHAVIOREFFECT_H_*/