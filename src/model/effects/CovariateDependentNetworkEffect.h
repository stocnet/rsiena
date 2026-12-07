/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: CovariateDependentNetworkEffect.h
 *
 * Description: This file contains the definition of the
 * CovariateDependentNetworkEffect class.
 *****************************************************************************/

#ifndef COVARIATEDEPENDENTNETWORKEFFECT_H_
#define COVARIATEDEPENDENTNETWORKEFFECT_H_

#include <cmath>
#include <vector>
#include "NetworkEffect.h"

namespace siena
{

// ----------------------------------------------------------------------------
// Section: Forward declarations
// ----------------------------------------------------------------------------

class ConstantCovariate;
class ChangingCovariate;
class BehaviorVariable;
class BehaviorLongitudinalData;
class ContinuousLongitudinalData;

// ----------------------------------------------------------------------------
// Section: Class definition
// ----------------------------------------------------------------------------

/**
 * The base class for network effects depending on an individual
 * covariate (constant, changing, or dependent behavior variable).
 */
class CovariateDependentNetworkEffect : public NetworkEffect
{
public:
	explicit CovariateDependentNetworkEffect(const EffectInfo * pEffectInfo);
	CovariateDependentNetworkEffect(const EffectInfo * pEffectInfo, const bool simulated);

	virtual void initialize(const Data * pData,
		State * pState,
		int period,
		Cache * pCache);
	virtual void initialize(const Data * pData, State * pState,
			State * pSimulatedState, int period, Cache * pCache);

protected:
	inline double value(const int i) const;
	double uncenteredValue(const int i) const;
	// nc indicates whether the covariate/behavior value should be non
	// centered; mirrors BehaviorEffect::resolvedValue
	double resolvedValue(const int i, bool nc) const;
	inline bool missing(int i) const;
	inline double actor_similarity(int i, int j) const;
	double covariateMaximum() const;
	double covariateMinimum() const;
	int covarN() const;
	ConstantCovariate * pConstantCovariate() const;
	ChangingCovariate * pChangingCovariate() const;
	BehaviorLongitudinalData * pBehaviorData() const;
    ContinuousLongitudinalData * pContinuousData() const;

private:
	//! If `1` value(), missing() and actor_similarity() returns the simulated value
	//! (if the covariate is a behavior) or the observed value at the end of the
	//! period.
	const int lSimulatedOffset {};

	ConstantCovariate * lpConstantCovariate;
	ChangingCovariate * lpChangingCovariate;
	BehaviorLongitudinalData * lpBehaviorData;
    ContinuousLongitudinalData * lpContinuousData;

	// The current value of a (discrete or continuous) behavior
    // variable per each actor.
	// This array is 0 for covariate-based effects.

	const int * lvalues {};
    const double * lcontinuousValues {};

	// Per-period cache, filled by cacheCovariate() at the end of initialize,
	// so that value(), missing() and actor_similarity() need no type
	// dispatch or out-of-line calls on the hot path (same values as before).
	void cacheCovariate();
	bool missingUncached(int i) const;
	double changingValueUncached(int i) const;
	// Constant covariate: its own arrays; changing covariate: copies for
	// this period (only when that observation exists, so that no observation
	// beyond the data is read in advance); otherwise 0.
	const double * lcovariateValues {};
	const bool * lcovariateMissing {};
	std::vector<double> lchangingValues;
	std::vector<char> lchangingMissing;
	bool lchangingCached {};
	// Overall mean of a (discrete or continuous) behavior variable.
	double lbehaviorMean {};
	// Range and similarity mean used by actor_similarity.
	double lsimilarityRange {};
	double lsimilarityMean {};
};

// ----------------------------------------------------------------------------
// Section: Inline methods
// ----------------------------------------------------------------------------

/**
 * Returns the covariate value for the given actor.
 * Note that this differs from what is done in BehaviorEffect,
 * where value is the non-centered and centeredValue is the centered value.
 */
double CovariateDependentNetworkEffect::value(const int i) const
{
	if (this->lcovariateValues)
	{
		return this->lcovariateValues[i];
	}
	if (this->lpChangingCovariate)
	{
		return this->changingValueUncached(i);
	}
	if (this->lpBehaviorData)
	{
		return this->lvalues[i] - this->lbehaviorMean;
	}
	return this->lcontinuousValues[i] - this->lbehaviorMean;
}

/**
 * Returns if the covariate value for the given actor is missing.
 */
bool CovariateDependentNetworkEffect::missing(int i) const
{
	if (this->lcovariateMissing)
	{
		return this->lcovariateMissing[i];
	}
	if (this->lchangingCached)
	{
		return this->lchangingMissing[i] != 0;
	}
	return this->missingUncached(i);
}

/**
 * Returns the centered similarity of the given actors:
 * 1 - |a - b| / range - similarity mean, computed from the uncentered
 * values exactly as Covariate::similarity and
 * Behavior/ContinuousLongitudinalData::similarity do.
 */
double CovariateDependentNetworkEffect::actor_similarity(int i, int j) const
{
	double a;
	double b;
	if (this->lcovariateValues)
	{
		a = this->lcovariateValues[i];
		b = this->lcovariateValues[j];
	}
	else if (this->lpChangingCovariate)
	{
		a = this->changingValueUncached(i);
		b = this->changingValueUncached(j);
	}
	else if (this->lpBehaviorData)
	{
		a = this->lvalues[i];
		b = this->lvalues[j];
	}
	else
	{
		a = this->lcontinuousValues[i];
		b = this->lcontinuousValues[j];
	}
	return 1.0 - std::fabs(a - b) / this->lsimilarityRange -
		this->lsimilarityMean;
}

}

#endif /*COVARIATEDEPENDENTNETWORKEFFECT_H_*/
