/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: SameCovariateTransitiveTripletsEffect.h
 *
 * Description: This file contains the declaration of the class
 * SameCovariateTransitiveTripletsEffect.
 *****************************************************************************/

#ifndef SAMECOVARIATETRANSITIVETRIPLETSEFFECT_H_
#define SAMECOVARIATETRANSITIVETRIPLETSEFFECT_H_

#include <vector>
#include "model/effects/NetworkEffect.h"
#include "CovariateDependentNetworkEffect.h"

namespace siena
{

class SameCovariateTransitiveTripletsEffect :
	public CovariateDependentNetworkEffect
{
public:
	SameCovariateTransitiveTripletsEffect(
			const EffectInfo * pEffectInfo, bool same);
	virtual double calculateContribution(int alter) const;
	SIENA_DECLARE_NETWORK_BATCH_CONTRIBUTIONS

protected:
	virtual double tieStatistic(int alter);

private:
	bool inequalityCondition(double a) const;
	// lsame indicates if the requirement in the condition is "same" or "different"
	bool lsame {};

	// Per-ministep work array for the batched contributions.
	mutable std::vector<int> lcount;
};

}

#endif /*SAMECOVARIATETRANSITIVETRIPLETSEFFECT_H_*/
