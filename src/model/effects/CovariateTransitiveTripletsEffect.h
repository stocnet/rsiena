/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: CovariateTransitiveTripletsEffect.h
 *
 * Description: This file contains the declaration of the class
 * CovariateTransitiveTripletsEffect.
 *****************************************************************************/

#ifndef COVARIATETRANSITIVETRIPLETSEFFECT_H_
#define COVARIATETRANSITIVETRIPLETSEFFECT_H_

#include <vector>
#include "model/effects/NetworkEffect.h"
#include "CovariateDependentNetworkEffect.h"

namespace siena
{

/**
 * This class defines the covariate transitive triplets effect for non-symmetric
 * networks.
 */
class CovariateTransitiveTripletsEffect : public CovariateDependentNetworkEffect
{
public:
	CovariateTransitiveTripletsEffect(const EffectInfo * pEffectInfo);

	virtual double calculateContribution(int alter) const;
	SIENA_DECLARE_NETWORK_BATCH_CONTRIBUTIONS

protected:
	virtual double tieStatistic(int alter);


	// Per-ministep work array for the batched contributions.
	mutable std::vector<double> lacc;
};

}

#endif /*COVARIATETRANSITIVETRIPLETSEFFECT_H_*/
