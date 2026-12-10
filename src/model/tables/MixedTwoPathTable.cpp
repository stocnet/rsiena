/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: MixedTwoPathTable.cpp
 *
 * Description: This file contains the implementation of the MixedTwoPathTable
 * class.
 *****************************************************************************/
#include <R_ext/Print.h>

#include "MixedTwoPathTable.h"
#include "network/IncidentTieIterator.h"
#include "network/CommonNeighborIterator.h"
#include "network/UnionNeighborIterator.h"
#include "network/OneModeNetwork.h"

namespace siena
{

// ----------------------------------------------------------------------------
// Section: Initialization
// ----------------------------------------------------------------------------

/**
 * Creates a new table for storing two-paths with the specified directions for
 * the first and the second tie.
 */
MixedTwoPathTable::MixedTwoPathTable(TwoNetworkCache * pOwner,
	Direction firstStepDirection,
	Direction secondStepDirection) : MixedEgocentricConfigurationTable(pOwner)
{
	this->lfirstStepDirection = firstStepDirection;
	this->lsecondStepDirection = secondStepDirection;
}


// ----------------------------------------------------------------------------
// Section: ConfigurationTable implementation
// ----------------------------------------------------------------------------

/**
 * Calculates the number of generalized two-paths between the ego and all
 * other actors.
 */
void MixedTwoPathTable::calculate()
{
	// Reset the counters to zeroes
	this->reset();
	if (this->lfirstStepDirection == FORWARD)
	{
		this->performFirstStep(
				this->pFirstNetwork()->outTies(this->ego()));
	}
	else if (this->lfirstStepDirection == BACKWARD)
	{
		this->performFirstStep(
				this->pFirstNetwork()->inTies(this->ego(), "mtpt1"));
	}
	else if (this->lfirstStepDirection == EITHER)
	{
		const OneModeNetwork * pOneModeFirstNetwork =
			dynamic_cast<const OneModeNetwork *>(this->pFirstNetwork());
		this->performFirstStep(
				pOneModeFirstNetwork->reciprocatedTies(this->ego()));
	}
	// Final case refers to RECIPROCAL
	else if (this->lfirstStepDirection == RECIPROCAL)
	{
		const OneModeNetwork * pOneModeFirstNetwork =
			dynamic_cast<const OneModeNetwork *>(this->pFirstNetwork());
		this->performFirstStep(
			pOneModeFirstNetwork->reciprocatedTies(this->ego()));
	}
}


/**
 * Performs the first step by iterating over the actors of the given
 * iterator and invoking the method for the second step.
 */
template<class Iterator>
void MixedTwoPathTable::performFirstStep(Iterator iter)
{
	// Templates on purpose: IncidentTieIterator and CommonNeighborIterator
	// have no common base class, and one with virtual valid(), actor() and
	// next() would add an indirect call for each tie in this inner loop
	// (two-path tables take 5 to 9% of the simulation time); with templates
	// these calls are inlined.

	// Try out all possible first steps

	while (iter.valid())
	{
		int middleActor = iter.actor();
		iter.next();
		// Choose the right iterator for the second step
		if (this->lsecondStepDirection == FORWARD)
		{
			this->performSecondStep(
					this->pSecondNetwork()->outTies(middleActor));
		}
		else if (this->lsecondStepDirection == BACKWARD)
		{
			this->performSecondStep(
					this->pSecondNetwork()->inTies(middleActor, "mtpt2"));
		}
		else if (this->lsecondStepDirection == EITHER)
		{
			const OneModeNetwork * pOneModeSecondNetwork =
				dynamic_cast<const OneModeNetwork *>(this->pSecondNetwork());
			this->performSecondStep(
				pOneModeSecondNetwork->eitherTies(middleActor));
		}
		// Final case refers to RECIPROCAL
		else if (this->lsecondStepDirection == RECIPROCAL)
		{
			const OneModeNetwork * pOneModeSecondNetwork =
				dynamic_cast<const OneModeNetwork *>(this->pSecondNetwork());
			this->performSecondStep(
					pOneModeSecondNetwork->reciprocatedTies(middleActor));
		}
	}
}


/**
 * Performs the second step by iterating over the actors of the given
 * iterator and incrementing their values that are stored in this table.
 */
template<class Iterator>
void MixedTwoPathTable::performSecondStep(Iterator iter)
{
	while (iter.valid())
	{
		this->ltable[iter.actor()]++;
		iter.next();
	}
}

}
