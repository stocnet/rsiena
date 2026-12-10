/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: CovariateDegreeFunction.h
 *
 * Description: This file contains the definition of the
 * CovariateDegreeFunction class.
 *****************************************************************************/

#ifndef COVARIATEDEGREEFUNCTION_H_
#define COVARIATEDEGREEFUNCTION_H_

#include <vector>
#include "CovariateNetworkAlterFunction.h"

namespace siena
{

class CovariateDegreeFunction: public CovariateNetworkAlterFunction
{
public:
	CovariateDegreeFunction(std::string networkName,
		std::string covariateName, bool excludeMissing,
						bool incoming, bool forEgo, bool sqrtVersion);

	using CovariateNetworkAlterFunction::initialize;
	virtual void initialize(const Data * pData,
		State * pState,
		int period,
		Cache * pCache);

		virtual double value(int alter) const;
	void values(const int * alters, int count, double * out) const override;

private:
	double tieSum(int actor) const;
	void updateTieSums() const;

	// For the alter versions (forEgo false) with a fixed covariate: the
	// sum over the ties of every actor, kept for the network state
	// (pointer, modificationCount) lsumsNetwork / lsumsCount. After a single
	// tie change only the sum of the actor whose ties changed is computed
	// again (the same sum in the same order, so the values are identical).
	mutable std::vector<double> ltieSums;
	mutable const Network * lsumsNetwork {};
	mutable int lsumsCount {};
	mutable bool lsumsValid {};
	bool lexcludeMissing {};
	bool lincoming {};
	bool lforEgo {};
	bool lsqrtVersion {};
};

}

#endif /* COVARIATEDEGREEFUNCTION_H_ */
