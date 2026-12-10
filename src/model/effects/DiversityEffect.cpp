/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: DiversityEffect.cpp
 *
 * Description: This file contains the implementation of the class
 * DiversityEffect.
 *****************************************************************************/

#include <cmath>
#include "DiversityEffect.h"
#include "data/NetworkLongitudinalData.h"
#include "network/Network.h"
#include "network/OneModeNetwork.h"
#include "network/IncidentTieIterator.h"
#include "network/AlterDiversity.h"

namespace siena
{

/**
 * Constructor.
 */
DiversityEffect::DiversityEffect(const EffectInfo * pEffectInfo, Kind kind,
	bool count) : CovariateDependentNetworkEffect(pEffectInfo), lkind(kind),
	lcount(count)
{
}

/**
 * Initializes this effect; the network counts as non-directed if all
 * observed networks are symmetric.
 */
void DiversityEffect::initialize(const Data * pData, State * pState,
	int period, Cache * pCache)
{
	CovariateDependentNetworkEffect::initialize(pData, pState, period,
		pCache);
	this->lsymmetric = false;
	const NetworkLongitudinalData * pNetworkData = this->pData();
	if (pNetworkData)
	{
		this->lsymmetric = true;
		for (int obs = 0; obs < pNetworkData->observationCount(); obs++)
		{
			const OneModeNetwork * pOneMode =
				dynamic_cast<const OneModeNetwork *>(
					pNetworkData->pNetwork(obs));
			if (!pOneMode || !pOneMode->symmetric())
			{
				this->lsymmetric = false;
			}
		}
	}
}

/**
 * D_a with the forced tie (none if forcedSender < 0).
 */
double DiversityEffect::diversity(int a, int forcedSender,
	int forcedReceiver, bool forcedPresent) const
{
	return alterDiversity(this->pNetwork(), a, this->lcount, forcedSender,
		forcedReceiver, forcedPresent, this->lsymmetric,
		[this](int r) { return this->value(r); },
		[this](int r) { return this->missing(r); }, this->lbuffer);
}

/**
 * The term of the dyadic effects for D_i and D_j.
 */
double DiversityEffect::dyadic(double di, double dj) const
{
	if (this->lkind == SAME)
	{
		return (di == dj) ? 1 : 0;
	}
	if (this->lkind == DIFF)
	{
		return di - dj;
	}
	return std::fabs(di - dj);
}

/**
 * s_ego with the tie ego -> forcedReceiver present or absent
 * (forcedReceiver < 0: the current network).
 */
double DiversityEffect::egoValue(int ego, int forcedReceiver,
	bool forcedPresent) const
{
	int forcedSender = (forcedReceiver >= 0) ? ego : -1;
	if (this->lkind == EGO)
	{
		return this->diversity(ego, forcedSender, forcedReceiver,
			forcedPresent);
	}
	double di = 0;
	if (this->lkind != ALTER)
	{
		di = this->diversity(ego, forcedSender, forcedReceiver,
			forcedPresent);
	}
	double statistic = 0;
	for (IncidentTieIterator iter = this->pNetwork()->outTies(ego);
		iter.valid();
		iter.next())
	{
		int j = iter.actor();
		if (j == forcedReceiver || j == ego || iter.value() < 1)
		{
			continue;
		}
		double dj = this->diversity(j, forcedSender, forcedReceiver,
			forcedPresent);
		statistic += (this->lkind == ALTER) ? dj : this->dyadic(di, dj);
	}
	if (forcedReceiver >= 0 && forcedPresent && forcedReceiver != ego)
	{
		double dj = this->diversity(forcedReceiver, forcedSender,
			forcedReceiver, forcedPresent);
		statistic += (this->lkind == ALTER) ? dj : this->dyadic(di, dj);
	}
	return statistic;
}

/**
 * The change of the statistic of the ego by the tie ego -> alter
 * (with the tie minus without).
 */
double DiversityEffect::calculateContribution(int alter) const
{
	return this->changeStatistic(this->ego(), alter);
}

/**
 * The change of s_ego by the tie ego -> alter in the current network
 * (with the tie minus without).
 */
double DiversityEffect::changeStatistic(int ego, int alter) const
{
	if (this->lkind == ALTER && !this->lsymmetric)
	{
		// D_alter does not depend on the tie ego -> alter
		return this->diversity(alter, -1, -1, false);
	}
	return this->egoValue(ego, alter, true) - this->egoValue(ego, alter, false);
}

/**
 * The statistic of the ego. Evaluation (the summation network is the
 * current network): s_ego. Endowment and creation (the summation network
 * holds the ties lost or gained in the period, the current network is
 * the one at the start of the period): the sum over these ties
 * ego -> j of the change statistic of ego -> j at the start of the
 * period, the term by which the tie enters the endowment or creation
 * function.
 */
double DiversityEffect::egoStatistic(int ego,
	const Network * pSummationTieNetwork)
{
	if (pSummationTieNetwork == this->pNetwork())
	{
		return this->egoValue(ego, -1, false);
	}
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

}