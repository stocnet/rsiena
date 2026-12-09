/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: NetworkDependentBehaviorEffect.cpp
 *
 * Description: This file contains the implementation of the
 * NetworkDependentBehaviorEffect class.
 *****************************************************************************/

#include <stdexcept>
//#include "R_ext/Print.h"
#include "NetworkDependentBehaviorEffect.h"
#include "data/Data.h"
#include "network/Network.h"
#include "model/variables/NetworkVariable.h"
#include "model/variables/BehaviorVariable.h"
#include "network/IncidentTieIterator.h"
#include "model/State.h"
#include "model/EpochSimulation.h"
#include "model/EffectInfo.h"
#include "model/tables/Cache.h"
#include "model/tables/NetworkCache.h"
#include "model/tables/EgocentricConfigurationTable.h"

using namespace std;

namespace siena
{

/**
 * Constructor.
 * @param[in] pEffectInfo the descriptor object of the effect
 */
NetworkDependentBehaviorEffect::NetworkDependentBehaviorEffect(
	const EffectInfo * pEffectInfo) :
	BehaviorEffect(pEffectInfo), //
	lSimulatedOffset(0), //
	ltotalAlterValues(0), //
	ltotalInAlterValues(0),
	lnumberAlterHigher(0),
	lnumberAlterLower(0),
	lnumberAlterEqual(0),
	lnumberAlterHigherPop(0),
	lnumberAlterLowerPop(0),
	lnumberAlterEqualPop(0)
{
	this->lpNetworkCache = 0;
	this->lpTwoPathTable = 0;
	this->lpReverseTwoPathTable = 0;
	this->lpInStarTable = 0;
	this->lpOutStarTable = 0;
	this->lpCriticalInStarTable = 0;
	this->lpRRTable = 0;
	this->lpRFTable = 0;
	this->lpRBTable = 0;
	this->lpFRTable = 0;
	this->lpBRTable = 0;
}

/**
 * Constructor.
 * @param[in] pEffectInfo the descriptor object of the effect
 * @param simulatedState If `true` the value(), missing() and similarity()
 *        functions uses the simulated state, if any or the value at the end
 *        of the period.
 */
NetworkDependentBehaviorEffect::NetworkDependentBehaviorEffect(
	const EffectInfo * pEffectInfo, bool simulatedState) :
	BehaviorEffect(pEffectInfo), //
	lSimulatedOffset(simulatedState ? 1 : 0), //
	ltotalAlterValues(0), //
	ltotalInAlterValues(0),
	lnumberAlterHigher(0),
	lnumberAlterLower(0),
	lnumberAlterEqual(0),
	lnumberAlterHigherPop(0),
	lnumberAlterLowerPop(0),
	lnumberAlterEqualPop(0)
{
	this->lpNetworkCache = 0;
	this->lpTwoPathTable = 0;
	this->lpReverseTwoPathTable = 0;
	this->lpInStarTable = 0;
	this->lpOutStarTable = 0;
	this->lpCriticalInStarTable = 0;
	this->lpRRTable = 0;
	this->lpRFTable = 0;
	this->lpRBTable = 0;
	this->lpFRTable = 0;
	this->lpBRTable = 0;
}

/**
 * Deallocates this effect object;
 */
NetworkDependentBehaviorEffect::~NetworkDependentBehaviorEffect()
{
	delete [] this->ltotalAlterValues;
	delete [] this->ltotalInAlterValues;
	delete [] this->lnumberAlterHigher;
	delete [] this->lnumberAlterLower;
	delete [] this->lnumberAlterEqual;
	delete [] this->lnumberAlterHigherPop;
	delete [] this->lnumberAlterLowerPop;
	delete [] this->lnumberAlterEqualPop;
}

/**
 * Initializes this effect.
 * @param[in] pData the observed data
 * @param[in] pState the current state of the dependent variables
 * @param[in] period the period of interest
 * @param[in] pCache the cache object to be used to speed up calculations
 */
void NetworkDependentBehaviorEffect::initialize(const Data * pData,
	State * pState,
	int period,
	Cache * pCache)
{
	BehaviorEffect::initialize(pData, pState, period, pCache);
	string networkName = this->pEffectInfo()->interactionName1();
	this->lpNetwork = pState->pNetwork(networkName);

	if (!this->lpNetwork) {
		throw logic_error("Network '" + networkName + "' expected.");
	}

	// clear old value arrays
	if (this->ltotalAlterValues)  delete [] this->ltotalAlterValues;
	if (this->ltotalInAlterValues) delete [] this->ltotalInAlterValues;
	if (this->lnumberAlterHigher) delete [] this->lnumberAlterHigher;
	if (this->lnumberAlterLower)  delete [] this->lnumberAlterLower;
	if (this->lnumberAlterEqual)  delete [] this->lnumberAlterEqual;
	if (this->lnumberAlterHigherPop) delete [] this->lnumberAlterHigherPop;
	if (this->lnumberAlterLowerPop)  delete [] this->lnumberAlterLowerPop;
	if (this->lnumberAlterEqualPop)  delete [] this->lnumberAlterEqualPop;
	// create new value arrays
	this->ltotalAlterValues  = new double[this->lpNetwork->n()];
	this->ltotalInAlterValues = new double[this->lpNetwork->m()];
	this->lnumberAlterHigher = new int[this->lpNetwork->n()];
	this->lnumberAlterLower  = new int[this->lpNetwork->n()];
	this->lnumberAlterEqual  = new int[this->lpNetwork->n()];
	this->lnumberAlterHigherPop = new int[this->lpNetwork->n()];
	this->lnumberAlterLowerPop  = new int[this->lpNetwork->n()];
	this->lnumberAlterEqualPop  = new int[this->lpNetwork->n()];
	this->resetMemo();

	this->lpNetworkCache = pCache->pNetworkCache(this->lpNetwork);

	this->lpTwoPathTable = this->lpNetworkCache->pTwoPathTable();
	this->lpReverseTwoPathTable = this->lpNetworkCache->pReverseTwoPathTable();
	this->lpInStarTable = this->lpNetworkCache->pInStarTable();
	this->lpOutStarTable = this->lpNetworkCache->pOutStarTable();
	this->lpCriticalInStarTable = this->lpNetworkCache->pCriticalInStarTable();
	this->lpRRTable = this->lpNetworkCache->pRRTable();
	this->lpRFTable = this->lpNetworkCache->pRFTable();
	this->lpRBTable = this->lpNetworkCache->pRBTable();
	this->lpFRTable = this->lpNetworkCache->pFRTable();
	this->lpBRTable = this->lpNetworkCache->pBRTable();
}

void NetworkDependentBehaviorEffect::initialize(const Data *pData,
	State *pState, State *pSimulatedState, int period, Cache *pCache)
{
	BehaviorEffect::initialize(pData, pState, period, pCache);
	string networkName = this->pEffectInfo()->interactionName1();
	this->lpNetwork = pState->pNetwork(networkName);

	if (!this->lpNetwork)
	{
		throw logic_error("Network '" + networkName + "' expected.");
	}

	// Select network state.
	if (lSimulatedOffset == 1)
	{
		this->lpNetwork = pSimulatedState->pNetwork(networkName);
	}
	else
	{
		this->lpNetwork = pState->pNetwork(networkName);
	}

	// clear old value arrays
	if (this->ltotalAlterValues)  delete [] this->ltotalAlterValues;
	if (this->ltotalInAlterValues) delete [] this->ltotalInAlterValues;
	if (this->lnumberAlterEqual)  delete [] this->lnumberAlterEqual;
	if (this->lnumberAlterHigher) delete [] this->lnumberAlterHigher;
	if (this->lnumberAlterLower)  delete [] this->lnumberAlterLower;
	if (this->lnumberAlterEqualPop)  delete [] this->lnumberAlterEqualPop;
	if (this->lnumberAlterHigherPop) delete [] this->lnumberAlterHigherPop;
	if (this->lnumberAlterLowerPop)  delete [] this->lnumberAlterLowerPop;
	// create new value arrays
	this->ltotalAlterValues  = new double[this->lpNetwork->n()];
	this->ltotalInAlterValues = new double[this->lpNetwork->m()];
	this->lnumberAlterEqual  = new int[this->lpNetwork->n()];
	this->lnumberAlterHigher = new int[this->lpNetwork->n()];
	this->lnumberAlterLower  = new int[this->lpNetwork->n()];
	this->lnumberAlterEqualPop  = new int[this->lpNetwork->n()];
	this->lnumberAlterHigherPop = new int[this->lpNetwork->n()];
	this->lnumberAlterLowerPop  = new int[this->lpNetwork->n()];
	this->resetMemo();
}

/**
 * Forgets all memoised rows (the arrays were reallocated or the network
 * may be a different object).
 */
void NetworkDependentBehaviorEffect::resetMemo()
{
	this->lstampOut.assign(this->lpNetwork->n(), 0);
	this->lstampIn.assign(this->lpNetwork->m(), 0);
	this->lepoch++;
	this->lsnapshotValid = false;
}

/**
 * Returns the total alter covariate value for the given actor.
 */
double NetworkDependentBehaviorEffect::totalAlterValue(int i) const
{
	if (this->lstampOut[i] != this->lepoch) this->computeOutRow(i);
	return this->ltotalAlterValues[i];
}


/**
 * Returns the total in-alter covariate value for the given actor.
 */
double NetworkDependentBehaviorEffect::totalInAlterValue(int i) const
{
	if (this->lstampIn[i] != this->lepoch) this->computeInRow(i);
	return this->ltotalInAlterValues[i];
}


/**
 * Returns the number of higher alter covariate values for the given actor.
 */
int NetworkDependentBehaviorEffect::numberAlterHigher(int i) const
{
	if (this->lstampOut[i] != this->lepoch) this->computeOutRow(i);
	return this->lnumberAlterHigher[i];
}

/**
 * Returns the number of lower alter covariate values for the given actor.
 */
int NetworkDependentBehaviorEffect::numberAlterLower(int i) const
{
	if (this->lstampOut[i] != this->lepoch) this->computeOutRow(i);
	return this->lnumberAlterLower[i];
}


/**
 * Returns the number of equal alter covariate values for the given actor.
 */
int NetworkDependentBehaviorEffect::numberAlterEqual(int i) const
{
	if (this->lstampOut[i] != this->lepoch) this->computeOutRow(i);
	return this->lnumberAlterEqual[i];
}



/**
 * Returns the number of higher alter covariate values,
 *  weighted by alter indegree, for the given actor.
 */
int NetworkDependentBehaviorEffect::numberAlterHigherPop(int i) const
{
	if (this->lstampOut[i] != this->lepoch) this->computeOutRow(i);
	return this->lnumberAlterHigherPop[i];
}

/**
 * Returns the number of lower alter covariate values,
 *  weighted by alter indegree, for the given actor.
 */
int NetworkDependentBehaviorEffect::numberAlterLowerPop(int i) const
{
	if (this->lstampOut[i] != this->lepoch) this->computeOutRow(i);
	return this->lnumberAlterLowerPop[i];
}


/**
 * Returns the number of equal alter covariate values,
 *  weighted by alter indegree, for the given actor.
 */
int NetworkDependentBehaviorEffect::numberAlterEqualPop(int i) const
{
	if (this->lstampOut[i] != this->lepoch) this->computeOutRow(i);
	return this->lnumberAlterEqualPop[i];
}

/**
 * Does the necessary preprocessing work for calculating the tie flip
 * contributions for a specific ego. This method must be invoked before
 * calling NetworkEffect::calculateTieFlipContribution(...).
 */
void NetworkDependentBehaviorEffect::preprocessEgo(int ego)
{
	BehaviorEffect::preprocessEgo(ego);
	// The per-actor alter statistics depend only on the network and the
	// behavior values, not on the ego. Before, they were recomputed for
	// all actors on every call, i.e. O(n + ties) per ego and O(n (n + ties))
	// per statistic evaluation. Now a new epoch starts only when the state
	// differs from the snapshot taken at the last change; rows are then
	// filled lazily, for the actors whose values are actually requested.
	// Values are computed exactly as before.
	const Network * pNetwork = this->pNetwork();
	int n = pNetwork->n();
	bool changed = !this->lsnapshotValid ||
		this->lsnapshotNetwork != pNetwork ||
		this->lsnapshotModificationCount != pNetwork->modificationCount() ||
		(int) this->lsnapshotValues.size() != n;
	if (!changed)
	{
		for (int i = 0; i < n; i++)
		{
			if (this->value(i) != this->lsnapshotValues[i])
			{
				changed = true;
				break;
			}
		}
	}
	if (changed)
	{
		this->lepoch++;
		this->lsnapshotValues.resize(n);
		for (int i = 0; i < n; i++)
		{
			this->lsnapshotValues[i] = this->value(i);
		}
		this->lsnapshotNetwork = pNetwork;
		this->lsnapshotModificationCount = pNetwork->modificationCount();
		this->lsnapshotValid = true;
	}
}


/**
 * Computes the out-alter statistics of actor i (formerly the body of the
 * first loop in preprocessEgo).
 * NOTE (pre-existing, kept): in the "equal" branch the in-degree is added
 * to lnumberAlterHigherPop, and lnumberAlterEqualPop is never incremented.
 */
void NetworkDependentBehaviorEffect::computeOutRow(int i) const
{
	const Network * pNetwork = this->pNetwork();
	int vego = this->value(i); // non-centered
	this->ltotalAlterValues[i] = 0;
	this->lnumberAlterHigher[i] = 0;
	this->lnumberAlterLower[i] = 0;
	this->lnumberAlterEqual[i] = 0;
	this->lnumberAlterHigherPop[i] = 0;
	this->lnumberAlterLowerPop[i] = 0;
	this->lnumberAlterEqualPop[i] = 0;
	if (pNetwork->outDegree(i) > 0)
	{
		for (IncidentTieIterator iter = pNetwork->outTies(i);
			 iter.valid();
			 iter.next())
		{
			int j = iter.actor();
			this->ltotalAlterValues[i] += this->centeredValue(j);
			if (this->value(j) > vego)
			{
				lnumberAlterHigher[i]++;
				lnumberAlterHigherPop[i] += pNetwork->inDegree(j);
			}
			else
			{
				if (this->value(j) < vego)
				{
					lnumberAlterLower[i]++;
					lnumberAlterLowerPop[i] += pNetwork->inDegree(j);
				}
				else
				{
					lnumberAlterEqual[i]++;
					lnumberAlterHigherPop[i] += pNetwork->inDegree(j);
				}
			}
		}
	}
	this->lstampOut[i] = this->lepoch;
}


/**
 * Computes the in-alter total of actor i (formerly the second loop in
 * preprocessEgo).
 */
void NetworkDependentBehaviorEffect::computeInRow(int i) const
{
	const Network * pNetwork = this->pNetwork();
	this->ltotalInAlterValues[i] = 0;
	if (pNetwork->inDegree(i) > 0)
	{
		for (IncidentTieIterator iter = pNetwork->inTies(i);
			 iter.valid();
			 iter.next())
		{
			int j = iter.actor();
			this->ltotalInAlterValues[i] += this->centeredValue(j);
		}
	}
	this->lstampIn[i] = this->lepoch;
}

}
