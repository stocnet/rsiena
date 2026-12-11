/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: DiffusionRateEffect.cpp
 *
 * Description: This file contains the implementation of the class
 * DiffusionRateEffect.
 *****************************************************************************/

#include <stdexcept>

#include <cmath>
#include <cstring>
#include "DiffusionRateEffect.h"
#include "utils/Utils.h"
#include "data/Data.h"
#include "model/State.h"
#include "model/EffectInfo.h"
#include "network/Network.h"
#include "model/tables/Cache.h"
#include "network/OneModeNetwork.h"
#include "model/variables/NetworkVariable.h"
#include "model/variables/BehaviorVariable.h"
#include "data/ConstantCovariate.h"
#include "data/ChangingCovariate.h"
#include "network/IncidentTieIterator.h"
#include <R_ext/Print.h>

using namespace std;

namespace siena
{

/**
 * Constructor.
 * @param[in] pEffectInfo the descriptor object of the effect
 */
DiffusionRateEffect::DiffusionRateEffect(const EffectInfo* pEffectInfo)
    : BehaviorRateEffect(pEffectInfo)
{
    // The network and covariates are set in initialize
    this->lpConstantCovariate = 0;
    this->lpChangingCovariate = 0;
    this->lpNetwork = 0;
}

/**
 * Deallocates this effect object;
 */
DiffusionRateEffect::~DiffusionRateEffect()
{
}

/**
 * Initializes this effect.
 * @param[in] pData the observed data
 * @param[in] pState the current state of the dependent variables
 * @param[in] period the period of interest
 * @param[in] pCache the cache object to be used to speed up calculations
 */
void DiffusionRateEffect::initialize(
    const Data* pData, 
    State* pState, 
    int period, 
    Cache* pCache)
{
    BehaviorRateEffect::initialize(pData, pState, period, pCache);
    string networkName = this->pEffectInfo()->interactionName1();
    this->lpNetwork = pState->pNetwork(networkName);

    if (!this->lpNetwork) {
		throw logic_error("Network '" + networkName + "' expected.");
	}

    string name = this->pEffectInfo()->interactionName2();
    // could just be done for those effects that need it?
    if(!name.empty())
    {
        this->lpConstantCovariate = pData->pConstantCovariate(name);
	    this->lpChangingCovariate = pData->pChangingCovariate(name);
    }
}


double DiffusionRateEffect::proximityValue(const Network* pNetwork, int i)
{
    throw std::logic_error("proximityValue not implemented for this effect type.");
}

/**
 * Abstract Threshold method, that has to be wrapped with the concrete
 * threshold values at construction from the concrete effect implementation class.
 */
double DiffusionRateEffect::applyThreshold(double value, int numInfectedAlter, int absThreshold, bool capAtThreshold)
{
    if (numInfectedAlter < absThreshold)
    {
        return 0.0;
    }

    return capAtThreshold ? std::min<double>(value, absThreshold) : value;
}

/**
 * Returns the rate contribution (for scores and statistics calculation).
 * Simple transformer: just returns the proximity value.
 */
double DiffusionRateEffect::calculateContribution(int i)
{
    return this->proximityValue(this->lpNetwork, i);
}

}