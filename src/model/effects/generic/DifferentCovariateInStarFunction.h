/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: DifferentCovariateInStarFunction.h
 *
 * Description: This file contains the definition of the
 * DifferentCovariateInStarFunction class.
 *****************************************************************************/

#ifndef DIFFERENTCOVARIATEINSTARFUNCTION_H_
#define DIFFERENTCOVARIATEINSTARFUNCTION_H_

#include <vector>
#include "CovariateNetworkAlterFunction.h"

namespace siena
{

class DifferentCovariateInStarFunction: public CovariateNetworkAlterFunction
{
public:
	DifferentCovariateInStarFunction(std::string networkName,
		std::string covariateName, bool excludeMissing, bool bothDifferent);

	using CovariateNetworkAlterFunction::initialize;
	virtual void initialize(const Data * pData,
		State * pState,
		int period,
		Cache * pCache);

		virtual double value(int alter) const;
	void values(const int * alters, int count, double * out) const override;

private:
	bool lexcludeMissing {};
	bool lnotBothDifferent {};

	// Work arrays for the batched values.
	mutable std::vector<int> lcount;
};

}

#endif /* DIFFERENTCOVARIATEINSTARFUNCTION_H_ */
