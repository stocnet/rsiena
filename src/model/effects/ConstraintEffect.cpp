/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: ConstraintEffect.cpp
 *
 * Description: This file contains the implementation of the class
 * ConstraintEffect.
 *****************************************************************************/

#include "ConstraintEffect.h"
#include "data/Data.h"
#include "data/NetworkLongitudinalData.h"
#include "model/EffectInfo.h"
#include "network/Network.h"
#include "network/IncidentTieIterator.h"

namespace siena
{

/**
 * Constructor.
 */
ConstraintEffect::ConstraintEffect(const EffectInfo * pEffectInfo,
	Kind kind) : NetworkEffect(pEffectInfo), lkind(kind)
{
	if (kind == DENSITY)
	{
		this->lconstraint.part(BurtConstraint::DENSITY);
	}
	else if (kind == HIERARCHY)
	{
		this->lconstraint.part(BurtConstraint::HIERARCHY);
	}
}

/**
 * Initializes this effect.
 */
void ConstraintEffect::initialize(const Data * pData, State * pState,
	int period, Cache * pCache)
{
	NetworkEffect::initialize(pData, pState, period, pCache);
	this->lversion = BurtConstraint::checkedVersion(
		this->pEffectInfo()->internalEffectParameter());
}

/**
 * The constraint of actor i (or the part of it given by the kind) in the
 * current network, with the forced tie (none if forcedSender < 0); 0 for
 * actors without contacts.
 */
double ConstraintEffect::constraint(int i, int forcedSender,
	int forcedReceiver, bool forcedPresent) const
{
	double c;
	if (this->lconstraint.calculate(this->pNetwork(), i, this->lversion,
		forcedSender, forcedReceiver, forcedPresent, c))
	{
		return c;
	}
	return 0;
}

/**
 * The change of the statistic of the ego by the tie ego -> alter
 * (the statistic with the tie minus that without).
 */
double ConstraintEffect::calculateContribution(int alter) const
{
	return this->changeStatistic(this->ego(), alter);
}

/**
 * The change of the statistic of the ego by the tie ego -> alter in the
 * current network (with the tie minus without).
 */
double ConstraintEffect::changeStatistic(int ego, int alter) const
{
	if (this->lkind == EGO || this->lkind == DENSITY ||
		this->lkind == HIERARCHY)
	{
		return this->constraint(ego, ego, alter, true) -
			this->constraint(ego, ego, alter, false);
	}
	if (this->lkind == ALTER_WITHOUT)
	{
		return this->constraint(alter, ego, alter, false);
	}
	// ALTER: sum_k x_ik c_k with the tie minus without; the tie i -> alter
	// may change the constraint of every out-alter k of i
	double change = this->constraint(alter, ego, alter, true);
	for (IncidentTieIterator iter = this->pNetwork()->outTies(ego);
		iter.valid();
		iter.next())
	{
		int k = iter.actor();
		if (k != alter && iter.value() >= 1)
		{
			change += this->constraint(k, ego, alter, true) -
				this->constraint(k, ego, alter, false);
		}
	}
	return change;
}

/**
 * The statistic of the ego. Evaluation (the summation network is the
 * current network): s_ego. Endowment and creation (the summation network
 * holds the ties lost or gained in the period; the current network is
 * the one at the start of the period for endowment and at the end for
 * creation): the sum over these ties ego -> j of the change statistic of
 * ego -> j in the current network.
 */
double ConstraintEffect::egoStatistic(int ego,
	const Network * pSummationTieNetwork)
{
	if (pSummationTieNetwork != this->pNetwork())
	{
		double statistic = 0;
		for (IncidentTieIterator iter = pSummationTieNetwork->outTies(ego);
			iter.valid();
			iter.next())
		{
			int j = iter.actor();
			if (j != ego && iter.value() >= 1)
			{
				statistic += this->changeStatistic(ego, j);
			}
		}
		return statistic;
	}
	if (this->lkind == EGO || this->lkind == DENSITY ||
		this->lkind == HIERARCHY)
	{
		return this->constraint(ego, -1, -1, false);
	}
	double statistic = 0;
	for (IncidentTieIterator iter = pSummationTieNetwork->outTies(ego);
		iter.valid();
		iter.next())
	{
		int j = iter.actor();
		if (iter.value() < 1)
		{
			continue;
		}
		if (this->lkind == ALTER)
		{
			statistic += this->constraint(j, -1, -1, false);
		}
		else
		{
			statistic += this->constraint(j, ego, j, false);
		}
	}
	return statistic;
}


}