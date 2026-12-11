/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: NetworkChange.cpp
 *
 * Description: This file contains the implementation of the class
 * NetworkChange.
 *****************************************************************************/

#include "data/ActorSet.h"
#include <R_ext/Print.h>
#include "NetworkChange.h"
#include "network/Network.h"
#include "data/NetworkLongitudinalData.h"
#include "model/variables/NetworkVariable.h"
#include "model/ml/Option.h"

namespace siena
{

/**
 * Constructs a new network ministep.
 * @param[in] pData the longitudinal data object for the
 * corresponding network variable
 * @param[in] ego the actor making the change
 * @param[in] alter the alter whose incoming tie is changed
 */
NetworkChange::NetworkChange(NetworkLongitudinalData * pData,
	int ego,
	int alter,
	bool diagonal) : MiniStep(pData, ego)
{
	this->lpData = pData;
	this->lalter = alter;
	this->pOption(new Option(pData->id(), ego, alter));
	this->diagonal(diagonal);
}


/**
 * Deallocates this ministep.
 */
NetworkChange::~NetworkChange()
{
}


/**
 * Returns if this ministep is changing a network variable.
 */
bool NetworkChange::networkMiniStep() const
{
	return true;
}


/**
 * Changes the given network variable according to this ministep.
 */
void NetworkChange::makeChange(DependentVariable * pVariable)
{
	MiniStep::makeChange(pVariable);

	if (!this->diagonal())
	{
		NetworkVariable * pNetworkVariable =
			static_cast<NetworkVariable *>(pVariable);
		int oldValue = pNetworkVariable->pNetwork()->tieValue(this->ego(),
			this->lalter);
		if (pVariable->pUndoLog())
		{
			pVariable->pUndoLog()->push_back(
				MLUndoRecord{pVariable, this->ego(), this->lalter, oldValue});
		}
		pNetworkVariable->pNetwork()->setTieValue(this->ego(),
			this->lalter,
			1 - oldValue);
	}
}


/**
 * Reverses makeChange: toggles the tie back.
 */
void NetworkChange::undoChange(DependentVariable * pVariable)
{
	if (!this->diagonal())
	{
		Network * pNetwork =
			static_cast<NetworkVariable *>(pVariable)->pNetwork();
		pNetwork->setTieValue(this->ego(), this->lalter,
			1 - pNetwork->tieValue(this->ego(), this->lalter));
	}
}


/**
 * Returns if the observed data for this ministep is missing at
 * either end of the given period.
 */
bool NetworkChange::missing(int period) const
{
	return this->missingStart(period) || this->missingEnd(period);
}

/**
 * Returns whether this ministep has an observed tie: false for the
 * no-change option of a bipartite network (alter equal to the number of
 * receivers).
 */
bool NetworkChange::hasTie() const
{
	return this->lpData->oneModeNetwork() ||
		this->alter() < this->lpData->pReceivers()->n();
}

/**
 * Returns if the observed data for this ministep is missing at
 * the start of the given period.
 */
bool NetworkChange::missingStart(int period) const
{
	return this->hasTie() &&
		this->lpData->missing(this->ego(), this->lalter, period);
}

/**
 * Returns if the observed data for this ministep is missing at
 * the end of the given period.
 */
bool NetworkChange::missingEnd(int period) const
{
	return this->hasTie() &&
		this->lpData->missing(this->ego(), this->lalter, period + 1);
}

/**
 * Returns a new ministep that reverses the effect of this ministep.
 */
MiniStep * NetworkChange::createReverseMiniStep() const
{
	return new NetworkChange(this->lpData,
		this->ego(),
		this->lalter, this->diagonal());
}
/**
 * Returns a new ministep that is a copy of this ministep.
 */
MiniStep * NetworkChange::createCopyMiniStep() const
{
	NetworkChange * pNetworkChange =  new NetworkChange(this->lpData,
		this->ego(), this->lalter, this->diagonal());
	return pNetworkChange;
}

}
