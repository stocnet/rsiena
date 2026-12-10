/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: SameCovariateOutStarFunction.h
 *
 * Description: This file contains the definition of the
 * SameCovariateOutStarFunction class.
 *****************************************************************************/

#ifndef SAMECOVARIATEOUTSTARFUNCTION_H_
#define SAMECOVARIATEOUTSTARFUNCTION_H_

#include <vector>
#include "CovariateNetworkAlterFunction.h"

namespace siena
{

class SameCovariateOutStarFunction: public CovariateNetworkAlterFunction
{
public:
	SameCovariateOutStarFunction(std::string networkName,
		std::string covariateName, bool excludeMissing);
		
	using CovariateNetworkAlterFunction::initialize;
	virtual void initialize(const Data * pData,
		State * pState,
		int period,
		Cache * pCache);

	virtual double value(int alter) const;
	void values(const int * alters, int count, double * out) const override;

private:
	bool lexcludeMissing {};

	// Work arrays for the batched values.
	mutable std::vector<int> lcount;
};

}

#endif /* SAMECOVARIATEOUTSTARFUNCTION_H_ */
