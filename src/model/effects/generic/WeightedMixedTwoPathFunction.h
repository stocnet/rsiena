/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: WeightedMixedTwoPathFunction.h
 *
 * Description: This file contains the definition of the
 * WeightedMixedTwoPathFunction class.
 *****************************************************************************/

#ifndef WEIGHTEDMIXEDTWOPATHFUNCTION_H_
#define WEIGHTEDMIXEDTWOPATHFUNCTION_H_

#include <vector>
#include "DyadicCovariateMixedNetworkAlterFunction.h"

namespace siena
{

class WeightedMixedTwoPathFunction: public DyadicCovariateMixedNetworkAlterFunction
{
public:
	WeightedMixedTwoPathFunction(std::string firstNetworkName,
		std::string secondNetworkName, std::string dyadicCovariateName, bool excludeMissing);

	using DyadicCovariateMixedNetworkAlterFunction::initialize;
	virtual void initialize(const Data * pData,
		State * pState, int period, Cache * pCache);

	virtual double value(int alter) const;
	void values(const int * alters, int count, double * out) const override;

private:
	bool lexcludeMissing {};

	// Work arrays for the batched values.
	mutable std::vector<double> lacc;
};

}

#endif /* WEIGHTEDMIXEDTWOPATHFUNCTION_H_ */
