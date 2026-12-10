/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: CovariateTransitiveMediatedTripletsEffect.h
 *
 * Description: This file contains the declaration of the class
 * CovariateTransitiveMediatedTripletsEffect.
 *****************************************************************************/

#ifndef COVARIATETRANSITIVEMEDIATEDTRIPLETSEFFECT_H_
#define COVARIATETRANSITIVEMEDIATEDTRIPLETSEFFECT_H_

#include <vector>
#include "CovariateDependentNetworkEffect.h"

namespace siena
{

/**
 * Transitive mediated triplets weighted by the covariate of the mediator
 * (transMedTripX), for directed networks:
 * s_i = sum_{j,h} x_ij x_hi x_hj v_h,
 * the transitive triplets h -> i, h -> j, i -> j in which i has the
 * mediating position, weighted by the covariate of h, the actor who
 * nominates both i and j.
 */
class CovariateTransitiveMediatedTripletsEffect :
	public CovariateDependentNetworkEffect
{
public:
	CovariateTransitiveMediatedTripletsEffect(const EffectInfo * pEffectInfo);

	virtual double calculateContribution(int alter) const;
	SIENA_DECLARE_NETWORK_BATCH_CONTRIBUTIONS

protected:
	virtual double tieStatistic(int alter);

private:
	double weightedOutStars(int alter, bool skipMissing) const;

	// Per-ministep work array for the batched contributions.
	mutable std::vector<double> lacc;
};

}

#endif /*COVARIATETRANSITIVEMEDIATEDTRIPLETSEFFECT_H_*/