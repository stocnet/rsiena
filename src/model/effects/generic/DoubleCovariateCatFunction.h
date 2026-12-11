/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: DoubleCovariateCatFunction.h
 *
 * Description: This file contains the definition of the
 * DoubleCovariateCatFunction class.
 *****************************************************************************/

#ifndef DOUBLECOVARIATECATFUNCTION_H_
#define DOUBLECOVARIATECATFUNCTION_H_

#include "DoubleCovariateFunction.h"
#include <string>
#include <vector>


namespace siena 
{

// ----------------------------------------------------------------------------
// Section: Forward declarations
// ----------------------------------------------------------------------------

class Network;


// ----------------------------------------------------------------------------
// Section: Class definition
// ----------------------------------------------------------------------------

/**
 * Defines an alter function that depends on two covariates or
 * behavior variables, and used specifically for sameXVInPop. 
 * Includes a bit of NetworkAlterFunction.h;
 * if more of NetworkAlterFunction is needed, that can be extended.
 */
class DoubleCovariateCatFunction: public DoubleCovariateFunction
{
public:
	DoubleCovariateCatFunction(std::string covariateName1, std::string covariateName2,
						std::string networkName, double parameter, bool excludeMissing,
						bool byTies);
	virtual ~DoubleCovariateCatFunction();
	using DoubleCovariateFunction::initialize;
	virtual void initialize(const Data * pData, State * pState, int period,
			Cache * pCache);
	virtual void preprocessEgo(int ego);	
	virtual double value(int alter) const;

protected:
	inline const Network * pNetwork() const;
	int firstCovariateNumbers(int a) const;
	int secondCovariateNumbers(int b) const;
	int numberCovariateTies(int b) const;

private:
	void countTies(int category, int * counts) const;

	const Network * lpNetwork;
	std::string lnetworkName {};

//	std::string lFirstCovariateName {};
//	std::string lSecondCovariateName {};
	bool lexcludeMissing {};
	bool lbyTies {};

	// An array of counts of tie values
	// between nodes with ego's covariate value and alters with specific covariate values
	int * lpNumberTieValues {};
	int * lpFirstCovariateNumbers {};
	int * lpSecondCovariateNumbers {};
	bool lroot {}; // should the square root be taken?
	bool laverage {}; // should the average be used?
	int lSecondMax {};

	// Counts of ties per category of the first covariate (rows) and value of
	// the second covariate, kept for constant and changing covariates while
	// the network does not change (see preprocessEgo).
	std::vector<std::vector<int> > lkeptCounts;
	std::vector<bool> lkeptValid;
	const Network * lpKeptNetwork {};
	int lkeptCount {};
};


// ----------------------------------------------------------------------------
// Section: Inline methods
// ----------------------------------------------------------------------------

const Network * DoubleCovariateCatFunction::pNetwork() const
{
	return this->lpNetwork;
}

}

#endif /* DOUBLECOVARIATECATFUNCTION_H_ */
