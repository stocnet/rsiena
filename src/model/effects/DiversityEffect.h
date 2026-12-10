/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: DiversityEffect.h
 *
 * Description: This file contains the declaration of the class
 * DiversityEffect.
 *****************************************************************************/

#ifndef DIVERSITYEFFECT_H_
#define DIVERSITYEFFECT_H_

#include <vector>
#include "CovariateDependentNetworkEffect.h"

namespace siena
{

/**
 * Network effects of the diversity D_i of covariate V among the alters of
 * actor i (see alterDiversity): the number of distinct values (count) or
 * the variance.
 *   EGO (egoDivX, egoVarX): s_i = D_i;
 *   ALTER (altDivX, altVarX): s_i = sum_j x_ij D_j;
 *   SAME (sameXVar): s_i = sum_j x_ij I{D_i = D_j};
 *   DIFF (varXDiff): s_i = sum_j x_ij (D_i - D_j);
 *   ABSDIFF (varXAbsDiff): s_i = sum_j x_ij |D_i - D_j|.
 * The change statistics are the differences of s_i with and without the
 * tie, including the change of D_i (and in non-directed networks of D_j).
 * Endowment and creation statistics: the sum of the change statistics
 * (at the start of the period) over the ties lost or gained.
 */
class DiversityEffect : public CovariateDependentNetworkEffect
{
public:
	enum Kind { EGO, ALTER, SAME, DIFF, ABSDIFF };

	DiversityEffect(const EffectInfo * pEffectInfo, Kind kind, bool count);

	virtual void initialize(const Data * pData, State * pState, int period,
		Cache * pCache);
	virtual double calculateContribution(int alter) const;

protected:
	virtual double egoStatistic(int ego,
		const Network * pSummationTieNetwork);

private:
	double diversity(int a, int forcedSender, int forcedReceiver,
		bool forcedPresent) const;
	double dyadic(double di, double dj) const;
	double egoValue(int ego, int forcedReceiver, bool forcedPresent) const;
	double changeStatistic(int ego, int alter) const;

	Kind lkind;
	bool lcount;
	bool lsymmetric {false};
	mutable std::vector<double> lbuffer;
};

}

#endif /*DIVERSITYEFFECT_H_*/