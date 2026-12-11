/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: CovariateNetworkAlterFunction.h
 *
 * Description: This file contains the definition of the
 * CovariateNetworkAlterFunction class.
 *****************************************************************************/


#ifndef COVARIATENETWORKALTERFUNCTION_H_
#define COVARIATENETWORKALTERFUNCTION_H_

#include <cmath>
#include <vector>

#include <string>
#include "NetworkAlterFunction.h"

namespace siena
{

// ----------------------------------------------------------------------------
// Section: Forward declarations
// ----------------------------------------------------------------------------

class Network;
class NetworkCache;
class ConstantCovariate;
class ChangingCovariate;
class BehaviorVariable;
class BehaviorLongitudinalData;


class CovariateNetworkAlterFunction: public NetworkAlterFunction
{
public:
	CovariateNetworkAlterFunction(std::string networkName, std::string covariateName);
	virtual ~CovariateNetworkAlterFunction();

	using NetworkAlterFunction::initialize;
	virtual void initialize(const Data * pData,
		State * pState, int period, Cache * pCache);
		
	virtual void preprocessEgo(int ego);

protected:

	// this is the overall observed mean;
	// except for centered actor covariates (not dependent behavior variables),
	// for which it is 0.
	double covmean() const;
// value of the covariate:
	inline double covvalue(int alter) const;
	// non-centered (raw) value: for a constant or changing covariate declared
	// centered, the stored value plus the observed mean; for behavior
	// variables the raw (non-mean-subtracted) value.
	double uncenteredCovvalue(int alter) const;
	// nc indicates whether the covariate/behavior value should be non
	// centered; mirrors BehaviorEffect::resolvedValue /
	// CovariateDependentNetworkEffect::resolvedValue
	double resolvedCovvalue(int alter, bool nc) const;
	int covIntValue(int i) const;
	inline bool missing(int i) const;
	int covariateN() const;
	double covariateMinimum() const;
	double covariateMaximum() const;
	inline double actor_similarity(int i, int j) const;
	ConstantCovariate * pConstantCovariate() const;
	ChangingCovariate * pChangingCovariate() const;
	BehaviorLongitudinalData * pBehaviorData() const;
	// True if the covariate values cannot change within the period
	// (constant covariate, or changing covariate cached for the period).
	bool covariateFixed() const { return this->lcovariateValues != 0; }

private:
	std::string lcovariateName {};
	int lperiod {};
	ConstantCovariate * lpConstantCovariate;
	ChangingCovariate * lpChangingCovariate;
	BehaviorLongitudinalData * lpBehaviorData;

	// The current value of a behavior variable per each actor.
	// This array is 0 for covariate-based effects.

	const int * lvalues {};

	// Per-period cache filled at the end of initialize, so that covvalue(),
	// missing() and actor_similarity() need no type dispatch or out-of-line
	// calls on the hot path (same values as before).
	void cacheCovariate();
	bool missingUncached(int i) const;
	double changingValueUncached(int i) const;
	// Constant covariate: its own arrays; changing covariate: copies for
	// this period (if that observation exists); otherwise 0.
	const double * lcovariateValues {};
	const bool * lcovariateMissing {};
	std::vector<double> lchangingValues;
	std::vector<char> lchangingMissing;
	bool lchangingCached {};
	double lbehaviorMean {};
	double lsimilarityRange {};
	double lsimilarityMean {};
};

/**
 * Returns the covariate value for the given actor.
 * For behavior, returns the centered value.
 */
double CovariateNetworkAlterFunction::covvalue(int alter) const
{
	if (this->lcovariateValues)
	{
		return this->lcovariateValues[alter];
	}
	if (this->lpChangingCovariate)
	{
		return this->changingValueUncached(alter);
	}
	return this->lvalues[alter] - this->lbehaviorMean;
}

/**
 * Returns if the covariate value for the given actor is missing.
 */
bool CovariateNetworkAlterFunction::missing(int i) const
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
 * Returns the centered similarity of the given actors (same expression as
 * Covariate::similarity and BehaviorLongitudinalData::similarity).
 */
double CovariateNetworkAlterFunction::actor_similarity(int i, int j) const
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
	else
	{
		a = this->lvalues[i];
		b = this->lvalues[j];
	}
	return 1.0 - std::fabs(a - b) / this->lsimilarityRange -
		this->lsimilarityMean;
}



}

#endif /* COVARIATENETWORKALTERFUNCTION_H_ */
