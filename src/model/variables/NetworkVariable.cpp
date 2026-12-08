/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: NetworkVariable.cpp
 *
 * Description: This file contains the implementation of the
 * NetworkVariable class.
 *****************************************************************************/
#include <algorithm>
#include <stdexcept>
#include <vector>
#include <cmath>
#include <R_ext/Print.h>
#include <R_ext/Arith.h>
#include <Rinternals.h>
#include "NetworkVariable.h"
#include "network/NetworkUtils.h"
#include "utils/Utils.h"
#include "utils/Random.h"
#include "utils/FastMath.h"
#include "data/ActorSet.h"
#include "network/Network.h"
#include "network/OneModeNetwork.h"
#include "network/IncidentTieIterator.h"
#include "network/iterators/UnionTieIterator.h"
#include "data/NetworkLongitudinalData.h"
#include "data/ConstantDyadicCovariate.h"
#include "data/ChangingDyadicCovariate.h"
#include "data/OneModeNetworkLongitudinalData.h"
#include "model/EpochSimulation.h"
#include "model/SimulationActorSet.h"
#include "model/Model.h"
#include "model/EffectInfo.h"
#include "model/effects/NetworkEffect.h"
#include "model/tables/Cache.h"
#include "model/tables/NetworkCache.h"
#include "model/ml/NetworkChange.h"
#include "model/filters/PermittedChangeFilter.h"
#include "model/ml/Chain.h"
#include "model/settings/Setting.h"

#include <algorithm>
#include <vector>
#include <cmath>

#include <R_ext/Error.h>
#include <R_ext/Print.h>
#include <R_ext/Arith.h>
#include <Rinternals.h>

using namespace std;

namespace
{
// Error text with the details that were printed with Rprintf before (which
// must not be called on a worker thread).
string nanScoreMessage(const char * what, int i, int ego, int alter, int m)
{
	return string(what) + " (effect " + to_string(i) + ", ego " +
		to_string(ego) + ", alter " + to_string(alter) + ", m " +
		to_string(m) + ")";
}

// a number for users: 1.2e+05, -3.4, nan, inf
string numberText(double x)
{
	char buffer[32];
	snprintf(buffer, sizeof(buffer), "%.3g", x);
	return buffer;
}

// the name of an effect as in the effects object: shortName, with its
// interaction variable(s) if any, of the dependent variable
string effectLabel(const siena::Effect * pEffect, const char * type)
{
	const siena::EffectInfo * pInfo = pEffect->pEffectInfo();
	string label = "'" + pInfo->effectName();
	if (!pInfo->interactionName1().empty())
	{
		label += " " + pInfo->interactionName1();
	}
	label += "'";
	if (string(type) != "eval")
	{
		label += " (" + string(type) + ")";
	}
	return label;
}

// scores[i] -= contributions[i][alters[q]] * probabilities[alters[q]] for
// q = 0, 1, ... in this order, for each effect i (accumulateScores). Four
// effects at a time, so that four independent sums are in flight.
void subtractExpectations(double * const * contributions, int effectCount,
	const int * alters, int alterCount, const double * probabilities,
	double * scores)
{
	int i = 0;
	for (; i + 4 <= effectCount; i += 4)
	{
		const double * c0 = contributions[i];
		const double * c1 = contributions[i + 1];
		const double * c2 = contributions[i + 2];
		const double * c3 = contributions[i + 3];
		double s0 = scores[i];
		double s1 = scores[i + 1];
		double s2 = scores[i + 2];
		double s3 = scores[i + 3];
		for (int q = 0; q < alterCount; q++)
		{
			int j = alters[q];
			double pj = probabilities[j];
			s0 -= c0[j] * pj;
			s1 -= c1[j] * pj;
			s2 -= c2[j] * pj;
			s3 -= c3[j] * pj;
		}
		scores[i] = s0;
		scores[i + 1] = s1;
		scores[i + 2] = s2;
		scores[i + 3] = s3;
	}
	for (; i < effectCount; i++)
	{
		const double * c = contributions[i];
		double s = scores[i];
		for (int q = 0; q < alterCount; q++)
		{
			int j = alters[q];
			s -= c[j] * probabilities[j];
		}
		scores[i] = s;
	}
}
}

namespace siena
{

SEXP getMiniStepDF(const MiniStep& miniStep);

// ----------------------------------------------------------------------------
// Section: Construction
// ----------------------------------------------------------------------------

/**
 * Creates a new network variable for the given observed data.
 * @param pSimulation the owner of this variable
 */
NetworkVariable::NetworkVariable(NetworkLongitudinalData * pData,
	EpochSimulation * pSimulation) :
		DependentVariable(pData->name(),
			pData->pActorSet(),
			pSimulation)
{
	this->lpData = pData;
	this->lpSenders = pSimulation->pSimulationActorSet(pData->pSenders());
	this->lpReceivers = pSimulation->pSimulationActorSet(pData->pReceivers());
	this->lpNetwork = 0;
	this->lactiveStructuralTieCount = new int[this->n()];
	int numberOfAlters;
	this->loneMode = pData->oneModeNetwork();
	if (this->loneMode)
	{
		this->lpNetwork = new OneModeNetwork(this->n(), false);
		numberOfAlters = this->m();
		this->lpermitted = new bool[this->m()];
		this->lprobabilities = new double[numberOfAlters];
	}
	else
	{
		this->lpNetwork = new Network(this->n(), this->m());
		numberOfAlters = this->m() + 1;
		// then numberOfAlters really is a misnomer
		this->lpermitted = new bool[numberOfAlters];
		this->lprobabilities = new double[numberOfAlters];
	}
	for (int i = 0; i < numberSettings(); i++) {
		lsettings[i]->initSetting(lpNetwork);
	}
	this->lsymmetricEvaluationEffectContribution = new double * [2];
	this->lsymmetricEndowmentEffectContribution = new double * [2];
	this->lsymmetricCreationEffectContribution = new double * [2];

	// Effect-major: [effect][alter], each effect one contiguous array of
	// numberOfAlters (was [alter][effect]; same values)
	this->levaluationEffectCount =
		pSimulation->pModel()->rEvaluationEffects(pData->name()).size();
	this->lendowmentEffectCount =
		pSimulation->pModel()->rEndowmentEffects(pData->name()).size();
	this->lcreationEffectCount =
		pSimulation->pModel()->rCreationEffects(pData->name()).size();
	this->levaluationEffectContribution =
		new double * [this->levaluationEffectCount + 1];
	this->lendowmentEffectContribution =
		new double * [this->lendowmentEffectCount + 1];
	this->lcreationEffectContribution =
		new double * [this->lcreationEffectCount + 1];
	for (int i = 0; i < this->levaluationEffectCount; i++)
	{
		this->levaluationEffectContribution[i] = new double[numberOfAlters];
	}
	for (int i = 0; i < this->lendowmentEffectCount; i++)
	{
		this->lendowmentEffectContribution[i] = new double[numberOfAlters];
	}
	for (int i = 0; i < this->lcreationEffectCount; i++)
	{
		this->lcreationEffectContribution[i] = new double[numberOfAlters];
	}
	for (int i = 0; i < 2; i++)
	{
		this->lsymmetricEvaluationEffectContribution[i] =
			new double[pSimulation->pModel()->
				rEvaluationEffects(pData->name()).size()];
		this->lsymmetricEndowmentEffectContribution[i] =
			new double[pSimulation->pModel()->
				rEndowmentEffects(pData->name()).size()];
		this->lsymmetricCreationEffectContribution[i] =
			new double[pSimulation->pModel()->
				rCreationEffects(pData->name()).size()];
	}

	this->lpNetworkCache =
		pSimulation->pCache()->pNetworkCache(this->lpNetwork);

	this->lalter = 0;

	this->lnetworkModelType = NetworkModelType(pData->modelType());
	// this is a conversion of type integer to enum type NetworkModelType
	this->lnetworkModelTypeDoubleStep = false;
	this->lnetworkDoubleStepProb = 0;

	if (this->loneMode)
	{
		if (this->lnetworkModelType == DOUBLESTEP25)
		{
			this->lnetworkModelTypeDoubleStep = true;
			this->lnetworkDoubleStepProb = 0.25;
		}
		if (this->lnetworkModelType == DOUBLESTEP50)
		{
			this->lnetworkModelTypeDoubleStep = true;
			this->lnetworkDoubleStepProb = 0.50;
		}
		if (this->lnetworkModelType == DOUBLESTEP75)
		{
			this->lnetworkModelTypeDoubleStep = true;
			this->lnetworkDoubleStepProb = 0.75;
		}
		if (this->lnetworkModelType == DOUBLESTEP100)
		{
			this->lnetworkModelTypeDoubleStep = true;
			this->lnetworkDoubleStepProb = 1.00;
		}
	}
}


/**
 * Deallocates this variable object.
 */
NetworkVariable::~NetworkVariable()
{
	for (int i = 0; i < numberSettings(); i++) {
		lsettings[i]->terminateSetting(lpNetwork);
	}
	delete this->lpNetwork;

	delete[] this->lactiveStructuralTieCount;
	delete[] this->lpermitted;
	delete[] this->lprobabilities;

	// Delete arrays of contributions (one per effect)
	for (int i = 0; i < this->levaluationEffectCount; i++)
	{
		delete[] this->levaluationEffectContribution[i];
	}
	for (int i = 0; i < this->lendowmentEffectCount; i++)
	{
		delete[] this->lendowmentEffectContribution[i];
	}
	for (int i = 0; i < this->lcreationEffectCount; i++)
	{
		delete[] this->lcreationEffectContribution[i];
	}

	for (int i = 0; i < 2; i++)
	{
		delete[] this->lsymmetricEvaluationEffectContribution[i];
		delete[] this->lsymmetricEndowmentEffectContribution[i];
		delete[] this->lsymmetricCreationEffectContribution[i];
	}

	delete[] this->levaluationEffectContribution;
	delete[] this->lendowmentEffectContribution;
	delete[] this->lcreationEffectContribution;

	delete[] this->lsymmetricEvaluationEffectContribution;
	delete[] this->lsymmetricEndowmentEffectContribution;
	delete[] this->lsymmetricCreationEffectContribution;

	this->lsymmetricEvaluationEffectContribution = 0;
	this->lsymmetricEndowmentEffectContribution = 0;
	this->lsymmetricCreationEffectContribution = 0;
	this->levaluationEffectContribution = 0;
	this->lendowmentEffectContribution = 0;
	this->lcreationEffectContribution = 0;
	this->lpData = 0;
	this->lpNetwork = 0;
	this->lactiveStructuralTieCount = 0;
	this->lpermitted = 0;
	this->lprobabilities = 0;

	// no need to delete lpChangeContribution since this is
	// handled by the MiniStep

	deallocateVector(this->lpermittedChangeFilters);
}


/**
 * Adds the given filter of permissible changes to the filters of this
 * variable. This variable becomes the owner of the filter, which means that
 * the filter will be deleted as soon as this variable is deleted.
 */
void NetworkVariable::addPermittedChangeFilter(PermittedChangeFilter * pFilter)
{
	this->lpermittedChangeFilters.push_back(pFilter);
}



// ----------------------------------------------------------------------------
// Section: Accessors
// ----------------------------------------------------------------------------

/**
 * Returns the set of actors acting as tie senders.
 */
const SimulationActorSet * NetworkVariable::pSenders() const
{
	return this->lpSenders;
}


/**
 * Returns the set of actors acting as tie receivers.
 */
const SimulationActorSet * NetworkVariable::pReceivers() const
{
	return this->lpReceivers;
}


/**
 * Returns the second dimension of this variable, namely, how many values
 * correspond to each actor. This number equals the number of receivers for
 * network variables.
 */
int NetworkVariable::m() const
{
	return this->lpReceivers->n();
}


/**
 * Indicates if this is a one-mode network, an attribute of the network
 */
bool NetworkVariable::oneModeNetwork() const
{
	return this->loneMode;
}


/**
 * Returns the longitudinal data object this variable is based on.
 */
LongitudinalData * NetworkVariable::pData() const
{
	return this->lpData;
}

/**
 * Sets the model type.
 */
void NetworkVariable::networkModelType(int type)
{
	this->lnetworkModelType = NetworkModelType(type);
}

/**
 * Returns the model type.
 */
NetworkModelType NetworkVariable::networkModelType() const
{
	return this->lnetworkModelType;
}

/**
 * Returns whether the model type is one of the symmetric type b models.
 */

bool NetworkVariable::networkModelTypeB() const
{
	return this->lnetworkModelType == BFORCE ||
		this->lnetworkModelType == BAGREE || this->lnetworkModelType == BJOINT;
}

/**
 * Returns whether the model type is one of the double step models.
 */

bool NetworkVariable::networkModelTypeDoubleStep() const
{
	return this->lnetworkModelTypeDoubleStep;
}

/**
 * Returns the probability for the DOUBLESTEP model.
 */
double NetworkVariable::networkDoubleStepProb() const
{
	return this->lnetworkDoubleStepProb;
}


// ----------------------------------------------------------------------------
// Section: Initialization
// ----------------------------------------------------------------------------

/**
 * Initializes this variable as of the beginning of the given period.
 */
void NetworkVariable::initialize(int period)
{
	DependentVariable::initialize(period);

	// Copy the respective observation

	if (this->oneModeNetwork())
	{
		OneModeNetwork * pNetwork =
			(OneModeNetwork *) this->lpNetwork;
		const OneModeNetwork * pObservedNetwork =
			(const OneModeNetwork *) this->lpData->pNetwork(period);

		// Use the copy assignment operator
		(*pNetwork) = (*pObservedNetwork);
	}
	else
	{
		// Use the copy assignment operator
		(*this->lpNetwork) = (*this->lpData->pNetwork(period));
	}

	// Initialize the counters with all structural ties, including those to
	// inactive actors.

	for (int i = 0; i < this->n(); i++)
	{
		this->lactiveStructuralTieCount[i] =
			this->lpData->structuralTieCount(i, period);
	}

	// Now subtract the structural ties to initially inactive actors.

	for (int i = 0; i < this->m(); i++)
	{
		if (!this->pReceivers()->active(i))
		{
			for (IncidentTieIterator iter =
					this->lpData->pStructuralTieNetwork(period)->inTies(i, "nwva");
				iter.valid();
				iter.next())
			{
				this->lactiveStructuralTieCount[iter.actor()]--;
			}
		}
	}

}


/**
 * Returns the current state of the network.
 */
Network * NetworkVariable::pNetwork() const
{
	return this->lpNetwork;
}


// ----------------------------------------------------------------------------
// Section: Composition change
// ----------------------------------------------------------------------------

/**
 * Updates the current network and other variables when an actor becomes
 * active.
 */
void NetworkVariable::actOnJoiner(const SimulationActorSet * pActorSet,
	int actor)
{
	DependentVariable::actOnJoiner(pActorSet, actor);

	const Network * pStartNetwork = this->lpData->pNetwork(this->period());

	if (pActorSet == this->pSenders())
	{
		// Activate the ties to active receivers according to the
		// initial observation of the period.

		for (IncidentTieIterator iter = pStartNetwork->outTies(actor);
			iter.valid();
			iter.next())
		{
			if (this->pReceivers()->active(iter.actor()))
			{
				this->lpNetwork->setTieValue(actor,
					iter.actor(),
					iter.value());
			}
		}

		// The rates need to be recalculated.
		this->invalidateRates();
	}

	if (pActorSet == this->pReceivers())
	{
		// Activate the ties from active senders according to the
		// initial observation of the period.

		for (IncidentTieIterator iter = pStartNetwork->inTies(actor, "nwvb");
			iter.valid();
			iter.next())
		{
			if (this->pSenders()->active(iter.actor()))
			{
				this->lpNetwork->setTieValue(iter.actor(),
					actor,
					iter.value());
			}
		}

		// Update the numbers of structural ties to active actors, as one actor
		// becomes active now.

		for (IncidentTieIterator iter =
				this->lpData->pStructuralTieNetwork(this->period())->inTies(
					actor, "nwvc");
			iter.valid();
			iter.next())
		{
			this->lactiveStructuralTieCount[iter.actor()]++;
		}

		// The rates need to be recalculated.
		this->invalidateRates();
	}
}


/**
 * Updates the current network and other variables when an actor becomes
 * inactive.
 */
void NetworkVariable::actOnLeaver(const SimulationActorSet * pActorSet,
	int actor)
{
	DependentVariable::actOnLeaver(pActorSet, actor);

	if (pActorSet == this->pSenders())
	{
		// Remove the ties from the given actor.
		this->lpNetwork->clearOutTies(actor);

		// The rates need to be recalculated.
		this->invalidateRates();
	}

	if (pActorSet == this->pReceivers())
	{
		// Remove the ties to the given actor.
		this->lpNetwork->clearInTies(actor);

		// Update the numbers of structural ties to active actors, as one actor
		// becomes inactive now.

		for (IncidentTieIterator iter =
				this->lpData->pStructuralTieNetwork(this->period())->inTies(
					actor, "nwvd");
			iter.valid();
			iter.next())
		{
			this->lactiveStructuralTieCount[iter.actor()]--;
		}

		// The rates need to be recalculated.
		this->invalidateRates();
	}
}


/**
 * Sets leavers values back to the value at the start of the simulation.
 *
 */
void NetworkVariable::setLeaverBack(const SimulationActorSet * pActorSet,
	int actor)
{
	if (pActorSet == this->pSenders())
	{
		// Reset ties from the given actor to values at start

		for (int i = 0; i < this->m(); i++)
		{
			if (i != actor)
			{
				this->lpNetwork->setTieValue(actor,
					i,
					this->lpData->tieValue(actor, i, this->period()));
			}
		}
	}

	if (pActorSet == this->pReceivers())
	{
		for (int i = 0; i < this->n(); i++)
		{
			if (i != actor)
			{
				this->lpNetwork->setTieValue(i,
					actor,
					this->lpData->tieValue(i, actor, this->period()));
			}
		}
	}
}


// ----------------------------------------------------------------------------
// Section: Changing the network
// ----------------------------------------------------------------------------

/**
 * Returns if the given actor can change the current state of this variable,
 * namely, it is active and at least one of the tie variables to active
 * receivers is not structurally determined.
 */
bool NetworkVariable::canMakeChange(int actor) const
{
	bool rc = DependentVariable::canMakeChange(actor);

	if (rc)
	{
		int activeAlterCount =
			this->lpReceivers->activeActorCount();

		if (this->oneModeNetwork())
		{
			// No loops are possible in one mode networks
			activeAlterCount--;
		}

		rc &= this->lpSenders->active(actor) &&
			this->lactiveStructuralTieCount[actor] < activeAlterCount;
	}

	return rc;
}


/**
 * Simulates a change of the network according to the choice of the given
 * actor. First, the actor chooses the alter based on the evaluation and
 * endowment functions, and then the tie to the selected alter is flipped.
 * Used for MoM.
 */
void NetworkVariable::makeChange(int actor)
{
	int m;
	this->lego = actor;
	bool accept = true;
	int alter;

	this->successfulChange(true);

	if (this->symmetric() && this->networkModelTypeB())
	{
		if (this->calculateModelTypeBProbabilities())
		{
			accept = nextDouble() < this->lsymmetricProbability;

			if (this->pSimulation()->needScores())
			{
				this->accumulateSymmetricModelScores(this->lalter, accept);
			}
		}
		else
		{
			this->successfulChange(false);
			return;
		}
		alter = this->lalter;
// this->lalter is determined in calculateModelTypeBProbabilities()
	}
	else
	{
		this->calculateTieFlipProbabilities();

		if (this->oneModeNetwork())
		{
			m = this->m();
		}
		else
		{
			m = this->m() + 1;
		}
		if (this->stepType() != -1)
		{
			if (!lsettings[stepType()]->validate(lpNetwork)) {
				successfulChange(false);
				lsettings[stepType()]->terminateSetting(ego());
				return;
			}
		}

		alter = nextIntWithProbabilities(m,	this->lprobabilities);

		if (this->lnetworkModelTypeDoubleStep)
		{
			this->lalter = alter;
		}

//		if (this->stepType() > 1) {
//			if (this->lpNetworkCache->outTieExists(alter)) {
//				this->successfulChange(false);
//				return;
//			}
//		}
		// Siena 3 checks in the diagonal case, so I do too temporarily.
		//if (alter != actor && !this->lpNetworkCache->outTieExists(alter) &&
		//	this->pSimulation()->pModel()->modelType() == AAGREE)
		if (this->symmetric() &&
			this->networkModelType() == AAGREE &&
			!this->lpNetworkCache->outTieExists(alter))
		{
			this->checkAlterAgreement(alter);
			double value = nextDouble();
			accept = value < this->lsymmetricProbability;

			if (this->pSimulation()->needScores())
			{
				this->addAlterAgreementScores(accept);
			}
		}

		if (this->pSimulation()->needScores())
		{
			this->accumulateScores(alter);
		}
		if (this->pSimulation()->needDerivatives())
		{
			this->accumulateDerivatives(); // ABC
		}
	}
//	 NB  the probabilities in the reported chain are probably wrong for !accept
	if (this->pSimulation()->pModel()->needChain())
	{
		// add ministep to chain
		MiniStep * pMiniStep;
		if (accept)
		{
			pMiniStep =
				new NetworkChange(this->lpData, actor, alter,
					this->diagonalMiniStep(actor, alter));
		}
		else
		{
			pMiniStep =
				new NetworkChange(this->lpData, actor, alter, true);
		}
		if (this->pSimulation()->pModel()->needChangeContributions())
		{
			pMiniStep->changeContributions(lpChangeContribution);
		}
		this->pSimulation()->pChain()->insertBefore(pMiniStep,
			this->pSimulation()->pChain()->pLast());
		if (!this->symmetric() || !this->networkModelTypeB())
		{
			pMiniStep->logChoiceProbability(log(this->lprobabilities[alter]));
			if (this->symmetric() &&
				this->networkModelType() == AAGREE)
			{
				pMiniStep->logChoiceProbability(pMiniStep->
					logChoiceProbability() + log(this->lsymmetricProbability));
			}
		}
		else
		{
			double probability = this->lsymmetricProbability;
			if (!accept)
			{
				probability = 1 - probability;
			}
			pMiniStep->logChoiceProbability(log(this->lalterProbability) +
				log(probability));
		}
	}
	// Make a change if we have a real alter (other than the ego or
	// the dummy for bipartite networks)

	if (accept && ((!this->oneModeNetwork() && alter < this->m()) ||
			(this->oneModeNetwork() && this->lego != alter)))
	{
		int currentValue = this->lpNetwork->tieValue(this->lego, alter);

		// Update the distance from the observed data at the beginning of the
		// period. Ties missing at any of the endpoints of the period
		// don't contribute to the distance

		// If network is symmetric, changes are in steps of two, otherwise 1
		int change = 1;
		if (this->oneModeNetwork())
		{
			if ((dynamic_cast<const OneModeNetworkLongitudinalData *>
					(this->lpData))->symmetric())
			{
				change = 2;
			}
		}
		if (!this->lpData->missing(this->lego, alter, this->period()) &&
			!this->lpData->missing(this->lego, alter, this->period() + 1))
		{
			if (this->lpData->tieValue(this->lego, alter, this->period()) ==
				currentValue)
			{
				this->simulatedDistance(this->simulatedDistance() + change);
			}
			else
			{
				this->simulatedDistance(this->simulatedDistance() - change);
			}
		}

		this->lpNetwork->setTieValue(this->lego, alter, 1 - currentValue);

		if (this->oneModeNetwork())
		{
			const OneModeNetworkLongitudinalData * pData =
				dynamic_cast<const OneModeNetworkLongitudinalData *>(
					this->pData());

			if (pData->symmetric())
			{
				this->lpNetwork->setTieValue(alter,
					this->lego,
					1 - currentValue);
			}
		}
	}
	if (stepType() != -1) {
		lsettings[stepType()]->terminateSetting(ego());
	}
}


/**
 * This method does some preprocessing to speed up subsequent queries regarding
 * the specified (usually current) ego.
 */
void NetworkVariable::preprocessEgo(int ego)
{
	// Let the effects do their preprocessing.

	this->preprocessEgo(this->pEvaluationFunction(), ego);
	this->preprocessEgo(this->pEndowmentFunction(), ego);
	this->preprocessEgo(this->pCreationFunction(), ego);
}


/**
 * This method does some preprocessing for each effect of the given
 * function to speed up subsequent queries regarding
 * the specified (usually current) ego.
 */
void NetworkVariable::preprocessEgo(const Function * pFunction, int ego)
{
	for (unsigned i = 0; i < pFunction->rEffects().size(); i++)
	{
		NetworkEffect * pEffect =
			(NetworkEffect *) pFunction->rEffects()[i];
		pEffect->preprocessEgo(ego);
	}
}


/**
 * Determines the set of actors that are allowed to act as alters in the next
 * tie flip, and stores this information in <code>lpermitted</code>.
 */
void NetworkVariable::calculatePermissibleChanges()
{
	NetworkLongitudinalData * pData = (NetworkLongitudinalData *) this->pData();

	int m = this->m();
	for (int i = 0; i < m; ++i)
	{
		this->lpermitted[i] = false;
	}

	Setting* curSetting = 0;
	ITieIterator* iter = 0;
	if (this->stepType() != -1)
	{
		curSetting = lsettings[stepType()];
		iter = curSetting->getSteps();
		m = curSetting->getSize();
	}

	// These do not change during the loop below; they were evaluated for
	// every alter before (out-of-line calls).
	const bool settingsStep = this->stepType() > -1;
	const bool oneMode = this->oneModeNetwork();
	const bool withdrawalPermitted = !pData->upOnly(this->period());
	const bool creationPermitted = (!pData->downOnly(this->period())) &&
		this->lpNetwork->outDegree(this->lego) < pData->maxDegree();

  // Test each alter if a tie flip to that alter is permitted according to
  // upOnly/downOnly flags and the max degree.
	for (int ii = 0; ii < m; ii++)
	{
		int i = ii;
		if (settingsStep) {
			if (!iter->valid()) {
				throw logic_error("size of iterator != size setting");
			}
			i = iter->actor();
			iter->next();
		}

		if (this->lpNetworkCache->outTieExists(i))
		{
			this->lpermitted[i] = withdrawalPermitted;
		}
		else if (i != this->lego || !oneMode)
		{
			// for comparability with siena3 this is not checked:
			//	this->pSimulation()->active(this->pReceivers(), i)
			this->lpermitted[i] = creationPermitted;
		}
		else
		{
			// It is okay to not make any change at all
			this->lpermitted[i] = true;
		}
	}
	if (iter != 0) {
		delete iter;
	}

	// Prohibit the change of structural ties

	for (IncidentTieIterator iter =
			 pData->pStructuralTieNetwork(this->period())->outTies(this->lego);
		 iter.valid();
		 iter.next())
	{
		this->lpermitted[iter.actor()] = false;
	}

	// Run the filters that may forbid some more changes

	for (unsigned i = 0; i < this->lpermittedChangeFilters.size(); i++)
	{
		PermittedChangeFilter * pFilter = this->lpermittedChangeFilters[i];
		//	Rprintf(" about to filter %d %d\n ", i, this->lpermitted[10]);
		pFilter->filterPermittedChanges(this->lego, this->lpermitted);
		//Rprintf(" filtered %d %d\n ", i, this->lpermitted[10]);
	}

	// ensure that no change is a permitted change
	if (this->oneModeNetwork())
	{
		this->lpermitted[lego] = true;
	} else {
		this->lpermitted[m] = true;
	}

}


/**
 * For each alter, this method calculates the contribution of each evaluation,
 * endowment, and tie creation effect if a tie from the ego to this alter was
 * flipped.
 * These contributions are stored in arrays
 * <code>levaluationEffectContribution</code>,
 * <code>lendowmentEffectContribution</code>, and
 * <code>lcreationEffectContribution</code>.
 *
 * Computing only the alters near ego, per class of effect, was tried
 * (identical results, but 1-3% faster at n = 300 and slower at n = 50) and
 * removed; see dev/fastpath/README.md and dev/CHANGES_robert.md, section 18.
 */
void NetworkVariable::calculateTieFlipContributions()
{
	int evaluationEffectCount = this->pEvaluationFunction()->rEffects().size();
	int endowmentEffectCount = this->pEndowmentFunction()->rEffects().size();
	int creationEffectCount = this->pCreationFunction()->rEffects().size();
	const vector<Effect *> & rEvaluationEffects =
		this->pEvaluationFunction()->rEffects();
	const vector<Effect *> & rEndowmentEffects =
		this->pEndowmentFunction()->rEffects();
	const vector<Effect *> & rCreationEffects =
		this->pCreationFunction()->rEffects();
	bool twoModeNetwork = !this->oneModeNetwork();

	int m = this->m();
	int alter = 0;
	Setting* curSetting = 0;
	ITieIterator* permIter = 0;
	if (this->stepType() != -1)
	{
		curSetting = lsettings[stepType()];
		permIter = curSetting->getPermittedSteps();
		m = curSetting->getPermittedSize();
	}
	// Pass 1: visit the alters in the same order as before (all alters, or
	// the permitted steps of the setting), fill the NaN / 0 entries, and
	// collect the alters that need contributions from the effects.
	//   evaluation: permitted && (two-mode || alter != ego); the sign is
	//               reversed for tie withdrawals.
	//   endowment:  permitted && tie to alter exists (withdrawal); negated.
	//   creation:   permitted && no tie to alter && (two-mode || alter != ego).
	// Pass 2 (effect-major): each effect computes the contributions for all
	// its alters in one batched call. Each contribution is a function of the
	// current state only, so the values are exactly those of the previous
	// alter-major loop; only the order of the (independent) calls changes.

	int maxAlters = max(m, this->m()) + 1;
	if ((int) this->levaluationAlters.size() < maxAlters)
	{
		this->levaluationAlters.resize(maxAlters);
		this->lendowmentAlters.resize(maxAlters);
		this->lcreationAlters.resize(maxAlters);
		this->lcontributionBuffer.resize(maxAlters);
		this->ltieFlipLogits.resize(maxAlters);
		this->levaluationSigns.resize(maxAlters);
		this->levaluationLogits.resize(maxAlters);
	}
	double * logits = this->ltieFlipLogits.data();
	// The per-alter contribution rows are only read by accumulateScores,
	// accumulateDerivatives and the change-contribution path. Otherwise
	// (e.g. phase 2) only the logits are needed and the scattered stores
	// into the rows are skipped.
	const Model * pModel = this->pSimulation()->pModel();
	const bool storeContributions = this->pSimulation()->needScores() ||
		this->pSimulation()->needDerivatives() || pModel->needChangeContributions();
	int * evaluationAlters = this->levaluationAlters.data();
	int * endowmentAlters = this->lendowmentAlters.data();
	int * creationAlters = this->lcreationAlters.data();
	double * buffer = this->lcontributionBuffer.data();
	int evaluationAlterCount = 0;
	int endowmentAlterCount = 0;
	int creationAlterCount = 0;

	for (int alteri = 0; alteri < m; alteri++)
	{
		alter = alteri;

		if (permIter != 0)
		{
			if (!permIter->valid()) {
				delete permIter;
				throw logic_error(
					"permitted iter length != settings permitted size");
			}
			alter = permIter->actor();
			permIter->next();
		}

		// alter = ego for one-mode networks means no change.
		// alter = m for two-mode networks means no change.
		// No change, zero contribution; this is done at the end
		// of calculateTieFlipContributions.

		bool permitted = this->lpermitted[alter];
		bool outTie = this->lpNetworkCache->outTieExists(alter);
		bool notEgo = twoModeNetwork || alter != this->lego;

		if (permitted)
		{
			logits[alter] = 0;
		}

		if (permitted && notEgo)
		{
			this->levaluationSigns[evaluationAlterCount] = outTie ? -1.0 : 1.0;
			evaluationAlters[evaluationAlterCount++] = alter;
		}
		else if (!permitted && storeContributions)
		{
			for (int i = 0; i < evaluationEffectCount; i++)
			{
				this->levaluationEffectContribution[i][alter] = R_NaN;
			}
		}

		// The endowment effects have non-zero contributions on tie
		// withdrawals only
		// TODO: Isn't there && (twoModeNetwork || alter != this->lego) missing?
		if (outTie && permitted)
		{
			endowmentAlters[endowmentAlterCount++] = alter;
		}
		else if (storeContributions)
		{
			double fill = permitted ? 0 : R_NaN;
			for (int i = 0; i < endowmentEffectCount; i++)
			{
				this->lendowmentEffectContribution[i][alter] = fill;
			}
		}

		// The tie creation effects have non-zero contributions on tie
		// creation only

		if (!outTie && permitted && notEgo)
		{
			creationAlters[creationAlterCount++] = alter;
		}
		else if (storeContributions)
		{
			double fill = permitted ? 0 : R_NaN;
			for (int i = 0; i < creationEffectCount; i++)
			{
				this->lcreationEffectContribution[i][alter] = fill;
			}
		}
	}
	if (permIter != 0) {
		delete permIter;
	}

	// The evaluation logits are accumulated in the contiguous array
	// evalLogits (index k) and copied to logits[alter] afterwards; the sign
	// of each alter (-1 for a withdrawal) was stored in pass 1. Every logit
	// is still 0 + p_1 c_1 + p_2 c_2 + ... in the order of the effects, with
	// -c computed as (-1.0) * c (exact), so the values are unchanged; the
	// loop is now branch-free and contiguous (vectorizable).
	const double * signs = this->levaluationSigns.data();
	double * evalLogits = this->levaluationLogits.data();
	for (int k = 0; k < evaluationAlterCount; k++)
	{
		evalLogits[k] = 0;
	}
	for (int i = 0; i < evaluationEffectCount; i++)
	{
		NetworkEffect * pEffect = (NetworkEffect *) rEvaluationEffects[i];
		const double parameter = pEffect->parameter();
		pEffect->calculateContributions(evaluationAlters,
			evaluationAlterCount, buffer);
		if (storeContributions)
		{
			for (int k = 0; k < evaluationAlterCount; k++)
			{
				// Tie withdrawals contribute in the opposite way
				double contribution = signs[k] * buffer[k];
				this->levaluationEffectContribution[i][evaluationAlters[k]] =
					contribution;
				evalLogits[k] += parameter * contribution;
			}
		}
		else
		{
			for (int k = 0; k < evaluationAlterCount; k++)
			{
				evalLogits[k] += parameter * (signs[k] * buffer[k]);
			}
		}
	}
	for (int k = 0; k < evaluationAlterCount; k++)
	{
		logits[evaluationAlters[k]] = evalLogits[k];
	}

	for (int i = 0; i < endowmentEffectCount; i++)
	{
		NetworkEffect * pEffect = (NetworkEffect *) rEndowmentEffects[i];
		const double parameter = pEffect->parameter();
		pEffect->calculateContributions(endowmentAlters,
			endowmentAlterCount, buffer);
		for (int k = 0; k < endowmentAlterCount; k++)
		{
			int a = endowmentAlters[k];
			double contribution = -buffer[k];
			if (storeContributions)
			{
				this->lendowmentEffectContribution[i][a] = contribution;
			}
			logits[a] += parameter * contribution;
		}
	}

	for (int i = 0; i < creationEffectCount; i++)
	{
		NetworkEffect * pEffect = (NetworkEffect *) rCreationEffects[i];
		const double parameter = pEffect->parameter();
		pEffect->calculateContributions(creationAlters,
			creationAlterCount, buffer);
		for (int k = 0; k < creationAlterCount; k++)
		{
			int a = creationAlters[k];
			if (storeContributions)
			{
				this->lcreationEffectContribution[i][a] = buffer[k];
			}
			logits[a] += parameter * buffer[k];
		}
	}

	// need to initialise the no-effect option of alter = this->m() for
	// twomode networks

	if (twoModeNetwork)
	{
		for (int i = 0; i < evaluationEffectCount; i++)
		{
			this->levaluationEffectContribution[i][m] = 0;
		}

		for (int i = 0; i < endowmentEffectCount; i++)
		{
			this->lendowmentEffectContribution[i][m] = 0;
		}

		for (int i = 0; i < creationEffectCount; i++)
		{
			this->lcreationEffectContribution[i][m] = 0;
		}
	}
	else
	{
		for (int i = 0; i < evaluationEffectCount; i++)
		{
			this->levaluationEffectContribution[i][this->lego] = 0;
		}

		for (int i = 0; i < endowmentEffectCount; i++)
		{
			this->lendowmentEffectContribution[i][this->lego] = 0;
		}

		for (int i = 0; i < creationEffectCount; i++)
		{
			this->lcreationEffectContribution[i][this->lego] = 0;
		}
	}

}


/**
 * If Settings model, chooses the setting;
 * calculates the probability of each actor
 * for being chosen as alter for the next tie flip.
 */
void NetworkVariable::calculateTieFlipProbabilities(int onlyAlter)
{
	NetworkLongitudinalData * pData = (NetworkLongitudinalData *) this->pData();
	// If a settings model, decide what to do. Pre-store probabilities
	this->getStepType();
//	if (this->stepType() > 1)
//	{
//		// clear settings vector
//		this->lsetting->clear();
//		// find the covariate and make a vector of potential alters
//		NetworkLongitudinalData * pNetworkData =
//			dynamic_cast<NetworkLongitudinalData *>(this->pData());
//		string settingName = pNetworkData->rSettingNames()[this->stepType()];
//		ConstantDyadicCovariate * pConstantCovariate =
//			this->pSimulation()->pData()->pConstantDyadicCovariate(settingName);
//	   ChangingDyadicCovariate * pChangingCovariate =
//			this->pSimulation()->pData()->pChangingDyadicCovariate(settingName);
//		map<int, double> row;
//		if (pConstantCovariate) // TODO: What is this?
//		{
//			row = pConstantCovariate->rRowValues(this->lego);
//		}
//		else if (pChangingCovariate)
//		{
//			row = pChangingCovariate->rRowValues(this->lego, this->period());
//		}
//		else
//		{
//			Rf_error("setting not found");
//		}
//		bool needEgo = true;
//		if (row.size() == 0)
//		{
//			this->lsetting->push_back(this->lego);
//			needEgo = false;
//		}
//
//		for (map<int, double>::iterator iter=row.begin();
//			 iter != row.end(); iter++ )
//		{
//			if (iter->first > this->lego && needEgo)
//			{
//				this->lsetting->push_back(this->lego);
//				needEgo = false;
//			}
//			this->lsetting->push_back(iter->first);
//		}
//		if (needEgo)
//		{
//			this->lsetting->push_back(this->lego);
//		}
//	}
//	// TODO: correct this->lsetting for primary setting
//	if (this->stepType() == 1)
//	{
//	{
//		delete this->lsetting;
//		this->lsetting = primarySetting(this->pNetwork(), this->lego);
//	}
	if (stepType() > -1)
	{
		initializeSetting();
		this->lpNetworkCache->stepTypeSet(stepType());
	}
	this->preprocessEgo(this->lego);
	this->calculatePermissibleChanges();
//	int m = this->m();
//
//	if (!this->oneModeNetwork())
//	{
//		m = this->m() + 1;
//	}
	// TODO: check correctness
	if (this->stepType() != -1)
	{
		lsettings[stepType()]->initPermittedSteps(lpermitted);
		// if there is only one permissable change (ego) return
		if (!lsettings[stepType()]->validate(lpNetwork))
		{
			return;
		}
	}
//		//  check we can find an ego in the setting
//		int numberPermitted = 0;
//		for (int i = 0; i < m; i++)
//		{
//			int ii = i;
//			if (this->stepType() > 0)
//			{
//				ii = (*this->lsetting)[i];
//			}
//			if (this->lpermitted[ii])
//			{
//				numberPermitted++;
//			}
//		}
//		int fastAlter = this->lego;
//
//		if (numberPermitted > 1)
//		{
//			while(fastAlter == this->lego && this->lpermitted[fastAlter])
//			{
//				fastAlter = nextInt(m);  // random number
//				if (this->stepType()  > 1)
//				{
//					fastAlter = (*this->lsetting)[fastAlter];
//				}
//			}
//		}
//		this->lsetting->clear();
//		this->lsetting->push_back(min(this->lego, fastAlter));
//		this->lsetting->push_back(max(this->lego, fastAlter));
//	}

	this->calculateTieFlipContributions();

	// Loop invariants, hoisted out of the per-alter loops below (these were
	// out-of-line accessor calls evaluated per alter and per effect).
	const vector<Effect *> & rEvaluationEffects =
		this->pEvaluationFunction()->rEffects();
	const vector<Effect *> & rEndowmentEffects =
		this->pEndowmentFunction()->rEffects();
	const vector<Effect *> & rCreationEffects =
		this->pCreationFunction()->rEffects();
	int evaluationEffectCount = rEvaluationEffects.size();
	int endowmentEffectCount = rEndowmentEffects.size();
	int creationEffectCount = rCreationEffects.size();
	const bool needChangeContributions =
		this->pSimulation()->pModel()->needChangeContributions();
	const int curStepType = this->stepType();
	const bool addUniversalOffset = (curStepType == 0) || (curStepType >= 2);

	if (needChangeContributions) {
		this->lpChangeContribution =
				new map<const EffectInfo *, vector<double> >();
// used to be  >[evaluationEffectCount+endowmentEffectCount+creationEffectCount];
		for (int i = 0; i < evaluationEffectCount; i++) {
			vector<double> vec(this->m(),0);
			this->lpChangeContribution->insert(make_pair(
						this->pEvaluationFunction()->rEffects()[i]->pEffectInfo(), vec));
		}
		for (int i = 0; i < endowmentEffectCount; i++)
		{
			vector<double> vec(this->m(),0);
			this->lpChangeContribution->insert(make_pair(
						this->pEndowmentFunction()->rEffects()[i]->pEffectInfo(), vec));
		}
		for (int i = 0; i < creationEffectCount; i++)
		{
			vector<double> vec(this->m(),0);
			this->lpChangeContribution->insert(make_pair(
						this->pCreationFunction()->rEffects()[i]->pEffectInfo(), vec));
		}
	}

	double total = 0;
	double maxValue = 0; // the maximum never can be less than 0
					// because there always is the no-change option
	int m = this->m(); // not this->m()+1 for two-mode network;
					// this is handled separately below
//	double primaryOffset = 0;

	Setting* curSetting = 0;
	ITieIterator* permIter = 0;
	if (this->stepType() != -1)
	{
		curSetting = lsettings[stepType()];
		permIter = curSetting->getPermittedSteps();
		m = curSetting->getPermittedSize();
		if (this->stepType() == 1)
		{
			int egoOutDegree = 0;
			egoOutDegree = this->lpNetwork->outDegree(this->lego);
			if (egoOutDegree > m)
			{
					throw std::runtime_error("outdegree > primary setting size");
			}
//			else if (egoOutDegree < m)
//			{
//				primaryOffset = -std::log(m - egoOutDegree);
//			}
		}
	}

	// calculate all contributions then subtract the largest to remove overflow
	int alter = 0;
	int sumPermitted = 0;
	for (int alteri = 0; alteri < m; alteri++)
	{
		alter = alteri;
		if (curSetting)
		{
			if (!permIter->valid())
			{
				throw std::runtime_error("permIter size differs from setting size");
			}
			alter = permIter->actor();
			permIter->next();
		}
		if (this->lpermitted[alter])
		{
			// Calculate the total contribution of all effects

			double contribution = 0;

			if (!needChangeContributions)
			{
				// Sum of parameter * contribution, accumulated per alter in
				// the same order (evaluation, then endowment or creation)
				// by calculateTieFlipContributions.
				contribution = this->ltieFlipLogits[alter];
				if (addUniversalOffset &&
					!this->lpNetworkCache->outTieExists(alter))
				{
					contribution += pData->universalOffset();
				}
			}
			else
			{
			double * const * evalContr = this->levaluationEffectContribution;
			for (int i = 0; i < evaluationEffectCount; i++)
			{
				Effect * pEffect = rEvaluationEffects[i];
				contribution += pEffect->parameter() * evalContr[i][alter];
				if (needChangeContributions)
				{
					(*this->lpChangeContribution)[pEffect->pEffectInfo()].at(alter) =
						evalContr[i][alter];
				}
			}

			if (this->lpNetworkCache->outTieExists(alter))
			{
				double * const * endowContr =
					this->lendowmentEffectContribution;
				for (int i = 0; i < endowmentEffectCount; i++)
				{
					Effect * pEffect = rEndowmentEffects[i];
					contribution += pEffect->parameter() * endowContr[i][alter];
					if (needChangeContributions)
					{
						(* this->lpChangeContribution)[pEffect->pEffectInfo()].at(alter) =
							endowContr[i][alter];
					}
				}
			}
			else
			{
				double * const * creatContr =
					this->lcreationEffectContribution;
				for (int i = 0; i < creationEffectCount; i++)
				{
					Effect * pEffect = rCreationEffects[i];
					contribution += pEffect->parameter() * creatContr[i][alter];
					if (needChangeContributions)
					{
						(* this->lpChangeContribution)[pEffect->pEffectInfo()].at(alter) =
							creatContr[i][alter];
					}
				}
//				for settings model:
				if (addUniversalOffset)
				{
					contribution += pData->universalOffset();
				}
//				else if (this->stepType() == 1)
//				{
//					contribution += primaryOffset;
//				}
			}
			}

			// The selection probability is the exponential of the total
			// contribution.
			this->lprobabilities[alter] = contribution;
			//	Rprintf("p1 %d %f \n", alter, contribution);
			sumPermitted++;
		}
		else
		{
			this->lprobabilities[alter] = R_NegInf;
		}
		maxValue = max(maxValue, this->lprobabilities[alter]);
	}

	if (permIter != 0)
	{
		permIter->reset();
	}

	if (curStepType == -1)
	{
		// all alters 0, ..., m - 1: the exponentials in one vectorized pass
		// (the values of fastExp; not permitted: exp(-inf) = 0), then the
		// sum in the order of the alters as before
		fastExpShifted(this->lprobabilities, m, maxValue);
		for (int a = 0; a < m; a++)
		{
			if (this->lpermitted[a])
			{
				total += this->lprobabilities[a];
			}
			else
			{
				this->lprobabilities[a] = 0;
			}
		}
	}
	else
	for (int alteri = 0; alteri < m; alteri++) {
		alter = alteri;

		if (!permIter->valid())
		{
			throw std::runtime_error("permitted iter length != settings permitted size");
		}
		alter = permIter->actor();
		permIter->next();

		if (this->lpermitted[alter])
		{
			this->lprobabilities[alter] -= 	maxValue;
			this->lprobabilities[alter] = fastExp(this->lprobabilities[alter]);
			total += this->lprobabilities[alter];
		}
		else
		{
			this->lprobabilities[alter] = 0;
		}
	}

	// reset m in case of settings
	m = this->m();
	if (!this->oneModeNetwork())
	{
		if (sumPermitted >= 2)
		{
			this->lprobabilities[m] = fastExp(-maxValue); // no-change option
			total += this->lprobabilities[m];
		}
		else
		{
			this->lprobabilities[m] = 1; // only the no-change option exists
			total = 1;
		}
		m++; // Watch out: this is meant only for the next normalization, keep
		     // this in mind if further statements are added to this procedure.
	}

	// delete iter
	if (permIter != 0)
	{
		permIter->reset();
	}

	// Normalize
	if (total > 0)
	{
		// multiply by the reciprocal instead of dividing per alter
		// (not bit-identical; differs in the last bit at most)
		const double reciprocalTotal = 1.0 / total;
		if (onlyAlter >= 0 && permIter == 0)
		{
			// Only one probability is needed (ML without scores): normalize
			// it as the loop below would, and leave the others.
			if (this->lpermitted[onlyAlter])
			{
				this->lprobabilities[onlyAlter] *= reciprocalTotal;
			}
			else
			{
				this->lprobabilities[onlyAlter] = 0;
			}
			return;
		}
		// this loop requires that permIter processes its entries in ascending order (which it does)
		for (int alter = 0; alter < m; alter++)
		{
			if (permIter != 0) // settings model
			{
				if (permIter->valid())
				{
					if (alter < permIter->actor())
					{
						lprobabilities[alter] = 0;
					}
					else
					{
						lprobabilities[alter] *= reciprocalTotal;
						permIter->next();
					}
				}
				else
				{
					lprobabilities[alter] = 0;
				}
			} // else non-settings model
			else if (lpermitted[alter])
			{
				this->lprobabilities[alter] *= reciprocalTotal;
			}
			else
			{
				this->lprobabilities[alter] = 0;
			}
		}
	}
	else
	{
		// (no Rprintf: this may run on a worker thread)
		if (permIter != 0)
		{
			delete permIter;
		}
		throw std::runtime_error(this->probabilityFailureMessage(total));
	}

	// delete iter
	if (permIter != 0) {
		delete permIter;
	}
}

/**
 * The message when the tie flip probabilities of the current ego are not
 * finite (calculateTieFlipProbabilities). The contributions of the effects
 * are computed again for the permitted alters (the state of the ego is still
 * set up), to name the effect responsible: a parameter that is not finite,
 * an effect whose contribution is not finite, or the effect with the largest
 * parameter * contribution (the exponential of more than about 700
 * overflows). Also lists the parameters of this variable that are largest
 * in absolute value.
 */
std::string NetworkVariable::probabilityFailureMessage(double total) const
{
	const char * types[3] = {"eval", "endow", "creation"};
	const vector<Effect *> * effects[3] = {
		&this->pEvaluationFunction()->rEffects(),
		&this->pEndowmentFunction()->rEffects(),
		&this->pCreationFunction()->rEffects()};

	// the permitted alters, as in calculateTieFlipContributions (all alters
	// without settings; the ego itself means no change)
	vector<int> alters;
	for (int a = 0; a < this->m(); a++)
	{
		if (this->lpermitted[a] && (!this->oneModeNetwork() || a != this->lego))
		{
			alters.push_back(a);
		}
	}

	string cause;
	string worstLabel;
	double worstValue = 0;
	vector<double> contributions(alters.size());
	vector<pair<double, string> > parameters;
	for (int t = 0; t < 3 && cause.empty(); t++)
	{
		for (Effect * pEffect : *effects[t])
		{
			double parameter = pEffect->parameter();
			string label = effectLabel(pEffect, types[t]);
			parameters.push_back(make_pair(parameter, label));
			if (!std::isfinite(parameter))
			{
				cause = "the parameter of effect " + label + " is " +
					numberText(parameter);
				break;
			}
			if (alters.empty())
			{
				continue;
			}
			((NetworkEffect *) pEffect)->calculateContributions(alters.data(),
				(int) alters.size(), contributions.data());
			for (unsigned k = 0; k < alters.size(); k++)
			{
				double c = contributions[k];
				if (!std::isfinite(c))
				{
					cause = "effect " + label + " gives " + numberText(c) +
						" for the tie to actor " + to_string(alters[k] + 1) +
						" (check its data and parameter, e.g. a covariate)";
					break;
				}
				if (std::fabs(parameter * c) > worstValue)
				{
					worstValue = std::fabs(parameter * c);
					worstLabel = label + " (parameter " + numberText(parameter) +
						", statistic " + numberText(c) + " for the tie to actor " +
						to_string(alters[k] + 1) + ")";
				}
			}
			if (!cause.empty())
			{
				break;
			}
		}
	}
	if (cause.empty())
	{
		// all terms finite: their sum overflowed (or the cause is elsewhere)
		cause = "parameter x statistic is too large; largest for " +
			(worstLabel.empty() ? string("no effect") : worstLabel);
	}

	// the largest parameters of this variable
	std::sort(parameters.begin(), parameters.end(),
		[](const pair<double, string> & a, const pair<double, string> & b)
		{
			double x = std::isfinite(a.first) ? std::fabs(a.first) : HUGE_VAL;
			double y = std::isfinite(b.first) ? std::fabs(b.first) : HUGE_VAL;
			return x > y;
		});
	string largest;
	for (unsigned i = 0; i < parameters.size() && i < 3; i++)
	{
		largest += (i ? ", " : "") + parameters[i].second + " " +
			numberText(parameters[i].first);
	}

	// (kept short: R truncates error messages at warning.length, 1000 by
	// default)
	return "\nNetwork '" + this->name() + "', actor " +
		to_string(this->lego + 1) + ", period " +
		to_string(this->period() + 1) +
		": the probabilities of the tie changes cannot be computed, because " +
		cause + ".\nUsually the estimation diverged: the data contain too "
		"little information about an effect (almost no variation, nearly the "
		"same as other effects, or its statistic at its minimum or maximum)."
		"\nLargest parameters now: " + largest + ".\nTry: remove this effect "
		"(or effects like it); start from a simpler model (prevAns); or a "
		"smaller firstg in sienaAlgorithmCreate.\n(total probability " +
		numberText(total) + ")";
}

/**
 * Updates the scores for effects according
 * to the current step in the simulation.
 */
void NetworkVariable::accumulateScores(int alter) const
{
	int m = this->m();
	int sumPermitted = 0;
	Setting* curSetting = 0;
	ITieIterator* permIter = 0;

	if (this->stepType() != -1)
	{
		curSetting = lsettings[stepType()];
		m = curSetting->getPermittedSize();
		sumPermitted = m;
		permIter = curSetting->getPermittedSteps();
	} else
	{
		if (!this->oneModeNetwork()) {
		m++;
	}
		if (alter >= m) {
			// no Rprintf: this may run on a worker thread
			throw std::runtime_error("alter too large (n = " +
				std::to_string(this->n()) + ", m = " + std::to_string(this->m()) +
				", alter = " + std::to_string(alter) + ")");
		}
	for (int h = 0; h < m; h++)
	{
		if (this->lpermitted[h]) sumPermitted++;
	}
	}
	if (sumPermitted <= 0)
	{
		throw std::runtime_error("nothing was permitted");
	}
	else if (sumPermitted >= 2)
		// if sumPermitted == 1, no contribution to scores
	{
		// Restructured (j-outer, effect-inner): the contribution rows
		// [j][.] are read sequentially, once per alter, instead of once per
		// effect with a stride. For every effect the subtractions happen in
		// the same order of j as before, so the scores are identical.
		const vector<Effect *> & rEvaluationEffects =
			this->pEvaluationFunction()->rEffects();
		const vector<Effect *> & rEndowmentEffects =
			this->pEndowmentFunction()->rEffects();
		const vector<Effect *> & rCreationEffects =
			this->pCreationFunction()->rEffects();
		int evaluationEffectCount = rEvaluationEffects.size();
		int endowmentEffectCount = rEndowmentEffects.size();
		int creationEffectCount = rCreationEffects.size();

		// three parts of one reused buffer (was: three vectors per call)
		this->lscoreBuffer.assign(evaluationEffectCount +
			endowmentEffectCount + creationEffectCount, 0.0);
		double * evaluationScores = this->lscoreBuffer.data();
		double * endowmentScores = evaluationScores + evaluationEffectCount;
		double * creationScores = endowmentScores + endowmentEffectCount;

		for (int i = 0; i < evaluationEffectCount; i++)
		{
			double score = this->levaluationEffectContribution[i][alter];
			if (R_IsNaN(score))
			{
				throw std::runtime_error(nanScoreMessage("nan score 41", i,
					this->lego, alter, m));
			}
			evaluationScores[i] = score;
		}
		if (this->lpNetworkCache->outTieExists(alter))
		{
			for (int i = 0; i < endowmentEffectCount; i++)
			{
				endowmentScores[i] += this->lendowmentEffectContribution[i][alter];
			}
		}
		else
		{
			for (int i = 0; i < creationEffectCount; i++)
			{
				creationScores[i] += this->lcreationEffectContribution[i][alter];
			}
		}

		if (curSetting) {
			permIter->reset();
		}

		// subtract the expectation (sum over all permitted alters).
		// First the permitted alters in the order of the iteration (all
		// alters, or the permitted steps of the setting), and those with and
		// without an out-tie; then per effect (contiguous [effect][alter]
		// arrays) the subtractions in that same order of the alters, so each
		// score gets exactly the operations of the former alter-outer loop.
		this->lscoreAlters.resize(m);
		this->lscoreTieAlters.resize(m);
		this->lscoreNoTieAlters.resize(m);
		int * alters = this->lscoreAlters.data();
		int * tieAlters = this->lscoreTieAlters.data();
		int * noTieAlters = this->lscoreNoTieAlters.data();
		int alterCount = 0;
		int tieAlterCount = 0;
		int noTieAlterCount = 0;
		for (int alteri = 0; alteri < m; alteri++)
		{
			int j = alteri;
			if (permIter)
			{
				if (!permIter->valid())
				{
					throw std::runtime_error("iterator not valid");
				}
				j = permIter->actor();
				permIter->next();
			}
			if (!this->lpermitted[j])
			{
				continue;
			}
			alters[alterCount++] = j;
			if (this->lpNetworkCache->outTieExists(j))
			{
				tieAlters[tieAlterCount++] = j;
			}
			else
			{
				noTieAlters[noTieAlterCount++] = j;
			}
		}
		const double * probabilities = this->lprobabilities;
		subtractExpectations(this->levaluationEffectContribution,
			evaluationEffectCount, alters, alterCount, probabilities,
			evaluationScores);
		subtractExpectations(this->lendowmentEffectContribution,
			endowmentEffectCount, tieAlters, tieAlterCount, probabilities,
			endowmentScores);
		subtractExpectations(this->lcreationEffectContribution,
			creationEffectCount, noTieAlters, noTieAlterCount, probabilities,
			creationScores);

		for (int i = 0; i < evaluationEffectCount; i++)
		{
			if (R_IsNaN(evaluationScores[i]))
			{
				throw std::runtime_error(nanScoreMessage("nan score 1", i,
					this->lego, alter, m));
			}
			const EffectInfo * pInfo = rEvaluationEffects[i]->pEffectInfo();
			double current = this->pSimulation()->score(pInfo);
			if (R_IsNaN(current))
			{
				throw std::runtime_error(nanScoreMessage("nan score 0", i,
					this->lego, alter, m));
			}
			this->pSimulation()->score(pInfo, current + evaluationScores[i]);
		}
		for (int i = 0; i < endowmentEffectCount; i++)
		{
			const EffectInfo * pInfo = rEndowmentEffects[i]->pEffectInfo();
			this->pSimulation()->score(pInfo,
				this->pSimulation()->score(pInfo) + endowmentScores[i]);
		}
		for (int i = 0; i < creationEffectCount; i++)
		{
			const EffectInfo * pInfo = rCreationEffects[i]->pEffectInfo();
			this->pSimulation()->score(pInfo,
				this->pSimulation()->score(pInfo) + creationScores[i]);
		}
	}
	if (permIter != 0)
	{
		delete permIter;
	}
}


// ----------------------------------------------------------------------------
// Section: symmetric networks methods
// ----------------------------------------------------------------------------

/**
 * Checks whether the alter would like to create the proposed link to the
 * current ego.
 */
void NetworkVariable::checkAlterAgreement(int alter)
{
	this->pSimulation()->pCache()->initialize(alter);
	this->preprocessEgo(alter);

	this->calculateSymmetricTieFlipContributions(this->lego, 1);

	this->calculateSymmetricTieFlipProbabilities(this->lego, 1, true);

	double probability = 0;
	double logprob = this->lsymmetricProbabilities[1];

	if (logprob > 0)
	{
		probability = 1.0 / (1.0 + exp(-logprob));
	}
	else
	{
		probability = exp(logprob);
		probability = probability / (1.0 + probability);
	}

	this->lsymmetricProbability = probability;
}

/**
 * Updates the scores for evaluation and endowment function effects according
 * to the current step in the simulation.
 */
void NetworkVariable::addAlterAgreementScores(bool accept)
{
	double probability = this->lsymmetricProbability;
	if (accept)
	{
		probability = 1 - probability;
	}

	for (unsigned i = 0;
		 i < this->pEvaluationFunction()->rEffects().size();
		 i++)
	{
		Effect * pEffect = this->pEvaluationFunction()->rEffects()[i];

		double score = this->lsymmetricEvaluationEffectContribution[1][i]
			* probability;

		if (!accept)
		{
 			score = -1 * score;
 		}
		this->pSimulation()->score(pEffect->pEffectInfo(),
			this->pSimulation()->score(pEffect->pEffectInfo()) + score);
	}
	for (unsigned i = 0;
		 i < this->pEndowmentFunction()->rEffects().size();
		 i++)
	{
		Effect * pEffect = this->pEndowmentFunction()->rEffects()[i];

		double score = 0;

		if (this->lpNetworkCache->outTieExists(this->lego))
		{
			score = this->lsymmetricEndowmentEffectContribution[1][i]
				* probability;
		}
		if (!accept)
 		{
 			score = -1 * score;
 		}

		this->pSimulation()->score(pEffect->pEffectInfo(),
			this->pSimulation()->score(pEffect->pEffectInfo()) + score);
	}

	for (unsigned i = 0;
		i < this->pCreationFunction()->rEffects().size();
		i++)
	{
		Effect * pEffect = this->pCreationFunction()->rEffects()[i];

		double score = 0;

		if (!this->lpNetworkCache->outTieExists(this->lego))
		{
			score = this->lsymmetricCreationEffectContribution[1][i]
				* probability;
		}

		if (!accept)
 		{
 			score = -score;
 		}

		this->pSimulation()->score(pEffect->pEffectInfo(),
			this->pSimulation()->score(pEffect->pEffectInfo()) + score);
	}
}
/**
 * Updates the scores for evaluation and endowment function effects according
 * to the current step in the simulation.
 */

void NetworkVariable::accumulateSymmetricModelScores(int alter, bool accept)
{
	double score = 0;
	double prEgo = 0;
	double prAlter = 0;
	double prSum = 0;

	switch(this->networkModelType())
	{
	case BFORCE:
		prEgo = this->lsymmetricProbabilities[0];
		for (unsigned i = 0;
			 i < this->pEvaluationFunction()->rEffects().size();
			 i++)
		{
			Effect * pEffect = this->pEvaluationFunction()->rEffects()[i];
			if (accept)
			{
				score = this->lsymmetricEvaluationEffectContribution[0][i]
					* (1 - prEgo);
			}
			else
			{
				score = -1 * this->lsymmetricEvaluationEffectContribution[0][i]
					* prEgo;
			}
			this->pSimulation()->score(pEffect->pEffectInfo(),
				this->pSimulation()->score(pEffect->pEffectInfo()) + score);
		}

		for (unsigned i = 0;
			 i < this->pEndowmentFunction()->rEffects().size();
			 i++)
		{
			Effect * pEffect = this->pEndowmentFunction()->rEffects()[i];

			if (this->lpNetworkCache->outTieExists(alter))
			{
				if (accept)
				{
					score =
						this->lsymmetricEndowmentEffectContribution[0][i]
						* (1 - prEgo);
				}
				else
				{
					score =  -1  * prEgo *
						this->lsymmetricEndowmentEffectContribution[0][i];
				}
				this->pSimulation()->score(pEffect->pEffectInfo(),
					this->pSimulation()->score(pEffect->pEffectInfo()) + score);
			}
		}

		for (unsigned i = 0;
			 i < this->pCreationFunction()->rEffects().size();
			 i++)
		{
			Effect * pEffect = this->pCreationFunction()->rEffects()[i];

			if (!this->lpNetworkCache->outTieExists(alter))
			{
				if (accept)
				{
					score =
						this->lsymmetricCreationEffectContribution[0][i] *
						(1 - prEgo);
				}
				else
				{
					score =  -prEgo *
						this->lsymmetricCreationEffectContribution[0][i];
				}
				this->pSimulation()->score(pEffect->pEffectInfo(),
					this->pSimulation()->score(pEffect->pEffectInfo()) + score);
			}
		}

		break;

	case BAGREE:
		prEgo = this->lsymmetricProbabilities[0];
		prAlter = this->lsymmetricProbabilities[1];

		for (unsigned i = 0;
			 i < this->pEvaluationFunction()->rEffects().size();
			 i++)
		{
			Effect * pEffect = this->pEvaluationFunction()->rEffects()[i];
			if (!this->lpNetworkCache->outTieExists(alter))
			{
				if (accept)
				{
					score = this->lsymmetricEvaluationEffectContribution[0][i]
						* (1 - prEgo)  +
						this->lsymmetricEvaluationEffectContribution[1][i]
						* (1 - prAlter);
				}
				else
				{
					score =  -1  * prAlter * prEgo * ((1 - prEgo) *
						this->lsymmetricEvaluationEffectContribution[0][i] +
							(1 - prAlter) *
						this->lsymmetricEvaluationEffectContribution[1][i]) /
						(1 - prEgo * prAlter);
				}
			}
			else
			{
				if (accept)
				{
					score = (1 - prEgo) * (1 - prAlter) *
						(this->lsymmetricEvaluationEffectContribution[0][i]
							* prEgo +
							this->lsymmetricEvaluationEffectContribution[1][i]
							* prAlter) /
						(prEgo + prAlter - prEgo * prAlter);
				}
				else
				{
					score = -1 *
						((this->lsymmetricEvaluationEffectContribution[0][i]
							* prEgo) +
							(this->lsymmetricEvaluationEffectContribution[1][i]
								* prAlter));
				}
			}

			this->pSimulation()->score(pEffect->pEffectInfo(),
				this->pSimulation()->score(pEffect->pEffectInfo()) + score);
		}

		for (unsigned i = 0;
			 i < this->pEndowmentFunction()->rEffects().size();
			 i++)
		{
			Effect * pEffect = this->pEndowmentFunction()->rEffects()[i];

			if (this->lpNetworkCache->outTieExists(alter))
			{
				if (accept)
				{
					score = (1 - prEgo) * (1 - prAlter) *
						(this->lsymmetricEndowmentEffectContribution[0][i]
							* prEgo + this->
							lsymmetricEndowmentEffectContribution[1][i]
							* prAlter) /
						(prEgo + prAlter - prEgo * prAlter);
				}
				else
				{
					score = -1 *
						((this->lsymmetricEndowmentEffectContribution[0][i]
							* prEgo) + (this->
								lsymmetricEndowmentEffectContribution[1][i]
								* prAlter));
				}

				this->pSimulation()->score(pEffect->pEffectInfo(),
					this->pSimulation()->score(pEffect->pEffectInfo()) + score);
			}
		}

		for (unsigned i = 0;
			 i < this->pCreationFunction()->rEffects().size();
			 i++)
		{
			Effect * pEffect = this->pCreationFunction()->rEffects()[i];

			if (!this->lpNetworkCache->outTieExists(alter))
			{
				if (accept)
				{
					score = (1 - prEgo) * (1 - prAlter) *
						(this->lsymmetricCreationEffectContribution[0][i] *
							prEgo +
							this->lsymmetricCreationEffectContribution[1][i] *
							prAlter) /
						(prEgo + prAlter - prEgo * prAlter);
				}
				else
				{
					score = -1 *
						(this->lsymmetricCreationEffectContribution[0][i] *
							prEgo +
							this->lsymmetricCreationEffectContribution[1][i] *
							prAlter);
				}
				this->pSimulation()->score(pEffect->pEffectInfo(),
					this->pSimulation()->score(pEffect->pEffectInfo()) + score);
			}

		}

		break;
	case BJOINT:

		prEgo = this->lsymmetricProbabilities[0];
		prAlter = this->lsymmetricProbabilities[1];
		prSum = prEgo + prAlter;
		if (prSum > 0)
		{
			prSum = 1.0 / (1.0 + exp(-prSum));
		}
		else
		{
			prSum = exp(prSum);
			prSum = prSum / (1.0 + prSum);
		}
		if (!accept)
		{
			prSum = 1.0 - prSum;
		}
		for (unsigned i = 0;
			 i < this->pEvaluationFunction()->rEffects().size();
			 i++)
		{
			Effect * pEffect = this->pEvaluationFunction()->rEffects()[i];
			score =  (1 - prSum) *
				(this->lsymmetricEvaluationEffectContribution[0][i] +
					this->lsymmetricEvaluationEffectContribution[1][i]);

			if (!accept)
			{
				score = -1 * score;
			}

			this->pSimulation()->score(pEffect->pEffectInfo(),
				this->pSimulation()->score(pEffect->pEffectInfo()) + score);
		}

		for (unsigned i = 0;
			 i < this->pEndowmentFunction()->rEffects().size();
			 i++)
		{
			Effect * pEffect = this->pEndowmentFunction()->rEffects()[i];

			if (this->lpNetworkCache->outTieExists(alter))
			{
				score = (1.0 - prSum) *
					(this->lsymmetricEndowmentEffectContribution[0][i] +
						this->lsymmetricEndowmentEffectContribution[1][i]);

				if (!accept)
				{
					score = -1 * score;
				}
				this->pSimulation()->score(pEffect->pEffectInfo(),
					this->pSimulation()->score(pEffect->pEffectInfo()) + score);
			}
		}

		if (!this->lpNetworkCache->outTieExists(alter))
		{
			for (unsigned i = 0;
				 i < this->pCreationFunction()->rEffects().size();
				 i++)
			{
				Effect * pEffect = this->pCreationFunction()->rEffects()[i];

				score = (1 - prSum) *
					(this->lsymmetricCreationEffectContribution[0][i] +
						this->lsymmetricCreationEffectContribution[1][i]);

				if (!accept)
				{
					score = -score;
				}

				this->pSimulation()->score(pEffect->pEffectInfo(),
					this->pSimulation()->score(pEffect->pEffectInfo()) +
						score);
			}
		}

		break;

	case NORMAL:
	case AFORCE:
	case AAGREE:
	case DOUBLESTEP25:
	case DOUBLESTEP50:
	case DOUBLESTEP75:
	case DOUBLESTEP100:
	case NETCONTEMP:
	case NOTUSED:
		break;
	}
}

/**
 * For the given alter, this method calculates the contribution of each
 * effect if a tie from the ego to the alter
 * was flipped. These contributions are stored in arrays
 * <code>lsymmetricEvaluationEffectContribution</code>,
 * <code>lsymmetricEndowmentEffectContribution</code>, and
 * <code>lsymmetricCreationEffectContribution</code>. The first entry of the
 * array is for the ego effects, the second for the alter, controlled by the
 * integer parameter sub (0 or 1), as we need to do it both ways round.
 * Always permitted, never bipartite. Since always permitted we don't need
 * nan's to indicate not permitted.
 */
void NetworkVariable::calculateSymmetricTieFlipContributions(int alter,
int sub)
{
	int evaluationEffectCount = this->pEvaluationFunction()->rEffects().size();
	int endowmentEffectCount = this->pEndowmentFunction()->rEffects().size();
	int creationEffectCount = this->pCreationFunction()->rEffects().size();
	const vector<Effect *> & rEvaluationEffects =
		this->pEvaluationFunction()->rEffects();
	const vector<Effect *> & rEndowmentEffects =
		this->pEndowmentFunction()->rEffects();
	const vector<Effect *> & rCreationEffects =
		this->pCreationFunction()->rEffects();

	for (int i = 0; i < evaluationEffectCount; i++)
	{
		NetworkEffect * pEffect =
			(NetworkEffect *) rEvaluationEffects[i];
		double contribution =
			pEffect->calculateContribution(alter);

		// Tie withdrawals contribute in the opposite way

		if (this->lpNetworkCache->outTieExists(alter))
 		{
 			contribution = -contribution;
 		}
		this->lsymmetricEvaluationEffectContribution[sub][i] = contribution;
	}

	// The endowment effects have non-zero contributions on tie
	// withdrawals only. The opposite is true for tie creation effects.

	if (this->lpNetworkCache->outTieExists(alter) )
	{
		for (int i = 0; i < endowmentEffectCount; i++)
		{
			NetworkEffect * pEffect =
				(NetworkEffect *) rEndowmentEffects[i];
			this->lsymmetricEndowmentEffectContribution[sub][i] =
				-pEffect->calculateContribution(alter);
		}

		for (int i = 0; i < creationEffectCount; i++)
		{
			this->lsymmetricCreationEffectContribution[sub][i] = 0;
		}
	}
	else
	{
		for (int i = 0; i < creationEffectCount; i++)
		{
			NetworkEffect * pEffect =
				(NetworkEffect *) rCreationEffects[i];
			this->lsymmetricCreationEffectContribution[sub][i] =
				pEffect->calculateContribution(alter);
		}

		for (int i = 0; i < endowmentEffectCount; i++)
		{
			this->lsymmetricEndowmentEffectContribution[sub][i] = 0;
		}
	}

}

/**
 * Calculates the linear combinations which will be used to create the
 * probabilities of accepting change for symmetric networks.
 */
void NetworkVariable::calculateSymmetricTieFlipProbabilities(int alter,
													int sub, bool aagree)
{
	NetworkLongitudinalData * pData = (NetworkLongitudinalData *) this->pData();
	int evaluationEffectCount = this->pEvaluationFunction()->rEffects().size();
	int endowmentEffectCount = this->pEndowmentFunction()->rEffects().size();
	int creationEffectCount = this->pCreationFunction()->rEffects().size();

	// Calculate the total contribution of all effects

	double contribution = 0;

	for (int i = 0; i < evaluationEffectCount; i++)
	{
		Effect * pEffect = this->pEvaluationFunction()->rEffects()[i];
		contribution +=
			pEffect->parameter() *
			this->lsymmetricEvaluationEffectContribution[sub][i];
	}

	if (this->lpNetworkCache->outTieExists(alter))
	{
		for (int i = 0; i < endowmentEffectCount; i++)
		{
			Effect * pEffect =
				this->pEndowmentFunction()->rEffects()[i];
			contribution +=
				pEffect->parameter() *
				this->lsymmetricEndowmentEffectContribution[sub][i];
		}
	}
	else
	{

		for (int i = 0; i < creationEffectCount; i++)
		{
			Effect * pEffect = this->pCreationFunction()->rEffects()[i];
			contribution +=
				pEffect->parameter() *
					this->lsymmetricCreationEffectContribution[sub][i];
		}
	}

	if (aagree && (sub==1))
	{
		this->lsymmetricProbabilities[sub] = contribution +
										pData->universalOffset();
	}
	else
	{
		this->lsymmetricProbabilities[sub] = contribution;
	}
}
/**
 * Proposes and calculates probabilities for change.
 * Used for symmetric networks with model types beginning with B only.
 */
bool NetworkVariable::calculateModelTypeBProbabilities()
{
	this->preprocessEgo(this->lego);
	this->calculatePermissibleChanges();

	// choose alter
	int alter = this->lego;

	vector<double> cumulativeRates(this->n());

	int numberPermitted = 0;
	for (int i = 0; i < this->n(); i++)
	{
		if (this->lpermitted[i] && i != this->lego)
		{
			numberPermitted++;
		}
		cumulativeRates[i] = this->rate(i);
		if (i > 0)
		{
			cumulativeRates[i] += cumulativeRates[i - 1];
		}

    }

	// The loop below redraws until alter != ego. If no actor other than ego
	// has a positive rate it could never end; then no alter is chosen
	// (handled as "no change" below). In all other cases the random draws
	// are exactly as before.
	double otherRates = cumulativeRates[this->n() - 1] - this->rate(this->lego);
	if (numberPermitted > 1 && otherRates > 0)
	{
		while (alter == this->lego)
		{
			alter = nextIntWithCumulativeProbabilities(this->n(),
				cumulativeRates.data());
		}
	}

	this->lalterProbability = this->rate(alter) / cumulativeRates[this->n() - 1];

	this->lalter = alter;
//	Rprintf("net ego %d alter %d\n",this->lego, this->lalter);

	if (numberPermitted == 0 ||  (!this->lpermitted[alter]) ||
		alter == this->lego)
	{
		return false;
	}

	// calculate the probabilities

	double probability = 0;
	double sumValue = 0;
	this->pSimulation()->pCache()->initialize(alter);
	this->preprocessEgo(alter);
	this->calculateSymmetricTieFlipContributions(this->lego, 1);
	this->calculateSymmetricTieFlipProbabilities(this->lego, 1, false);

	this->pSimulation()->pCache()->initialize(this->lego);
	this->preprocessEgo(this->lego);
	this->calculateSymmetricTieFlipContributions(alter, 0);
	this->calculateSymmetricTieFlipProbabilities(alter, 0, false);
	switch(this->networkModelType())
	{
	case BFORCE:
		if (this->lsymmetricProbabilities[0] > 0)
		{
			probability = 1.0 / ( 1.0 + exp(-this->lsymmetricProbabilities[0]));
		}
		else
		{
			probability = exp(this->lsymmetricProbabilities[0]);
			probability = probability / (1.0 + probability);
		}
		this->lsymmetricProbabilities[0] = probability;
		break;

	case BAGREE:
		if (this->lsymmetricProbabilities[0] > 0)
		{
			probability = 1.0 / (1.0 + exp(-this->lsymmetricProbabilities[0]));
		}
		else
		{
			probability = exp(this->lsymmetricProbabilities[0]);
			probability = probability / (1.0 + probability);
		}
		this->lsymmetricProbabilities[0] = probability;

		if (this->lsymmetricProbabilities[1] > 0)
		{
			probability = 1.0 / (1.0 + exp(this->lsymmetricProbabilities[1]));

		}
		else
		{
			probability = exp(this->lsymmetricProbabilities[1]);
			probability = probability / (1.0 + probability);
		}
		this->lsymmetricProbabilities[1] = probability;

		if (!this->lpNetworkCache->outTieExists(alter))
		{
			probability = this->lsymmetricProbabilities[0] *
				this->lsymmetricProbabilities[1];
		}
		else
		{
			probability = this->lsymmetricProbabilities[0] +
				this->lsymmetricProbabilities[1] -
				this->lsymmetricProbabilities[0] *
				this->lsymmetricProbabilities[1];
		}
		break;

	case BJOINT:
		sumValue = this->lsymmetricProbabilities[0] +
			this->lsymmetricProbabilities[1];
		if (sumValue > 0)
		{
			probability = 1.0 / (1.0 + exp(-this->lsymmetricProbabilities[0] -
					this->lsymmetricProbabilities[1]));
		}
		else
		{
			probability = exp(this->lsymmetricProbabilities[0] +
				this->lsymmetricProbabilities[1]);
			probability = probability / (1.0 + probability);
		}
		break;

	case NORMAL:
	case AFORCE:
	case AAGREE:
	case NOTUSED:
	case DOUBLESTEP25:
	case DOUBLESTEP50:
	case DOUBLESTEP75:
	case DOUBLESTEP100:
	case NETCONTEMP:
		break;
	}

	this->lsymmetricProbability = probability;

	return true;
	// accept = nextDouble() < probability;

	// if (this->pSimulation()->needScores())
	// {
	// 	this->accumulateSymmetricModelScores(alter, accept);
	// }

	// return accept;
}

// ----------------------------------------------------------------------------
// Section: Maximum likelihood related methods
// ----------------------------------------------------------------------------

/**
 * Calculates the probability of the given ministep assuming that the
 * ego of the ministep will change this variable.
 */
double NetworkVariable::probability(MiniStep * pMiniStep)
{
	// Initialize the cache object for the current ego
	this->pSimulation()->pCache()->initialize(pMiniStep->ego());

	NetworkChange * pNetworkChange =
		dynamic_cast<NetworkChange *>(pMiniStep);
	this->lego = pNetworkChange->ego();
	if (this->symmetric() && this->networkModelTypeB())
	{
		this->calculateModelTypeBProbabilities();
		if (this->pSimulation()->needScores())
		{
			this->accumulateSymmetricModelScores(pNetworkChange->alter(),
				!pNetworkChange->diagonal());
		}
		// TODO no derivatives for symmetric models yet
		// if (this->pSimulation()->needDerivatives())
		// {
		// 	this->accumulateDerivatives();
		// }
	}
	else
	{
		const bool scores = this->pSimulation()->needScores();
		const bool derivatives = this->pSimulation()->needDerivatives();
		// without scores and derivatives only the probability of this alter
		// is used
		this->calculateTieFlipProbabilities(scores || derivatives ? -1 :
			pNetworkChange->alter());
		if (scores)
		{
			this->accumulateScores(pNetworkChange->alter());
		}
		if (derivatives)
		{
			this->accumulateDerivatives();
		}
	}
	return this->lprobabilities[pNetworkChange->alter()];
}

/**
 * localML with alter-local effects (MLSimulation::
 * alterLocalChoiceProbability): the logits of the tie flips of ego to the
 * count given alters in the current state, -inf for those not permitted.
 * The operations are those of calculateTieFlipContributions and
 * calculateTieFlipProbabilities (without settings, so no universal offset),
 * in the same order, so the values are the same. Returns false, computing
 * nothing, if this is not possible.
 */
bool NetworkVariable::tieFlipLogits(int ego, const int * alters, int count,
	double * logits)
{
	if (this->numberSettings() > 0 || this->symmetric() ||
		!this->oneModeNetwork() ||
		this->pSimulation()->pModel()->needChangeContributions())
	{
		return false;
	}
	this->pSimulation()->pCache()->initialize(ego);
	this->lego = ego;
	this->getStepType();
	this->preprocessEgo(ego);
	// Whether the alters are permitted, as calculatePermissibleChanges finds
	// it for all alters; with filters (other networks) that is called.
	NetworkLongitudinalData * pData = (NetworkLongitudinalData *) this->pData();
	const bool filters = !this->lpermittedChangeFilters.empty();
	if (filters)
	{
		this->calculatePermissibleChanges();
	}
	const bool withdrawalPermitted = !pData->upOnly(this->period());
	const bool creationPermitted = (!pData->downOnly(this->period())) &&
		this->lpNetwork->outDegree(ego) < pData->maxDegree();
	const Network * pStructural =
		pData->pStructuralTieNetwork(this->period());

	const vector<Effect *> & rEvaluationEffects =
		this->pEvaluationFunction()->rEffects();
	const vector<Effect *> & rEndowmentEffects =
		this->pEndowmentFunction()->rEffects();
	const vector<Effect *> & rCreationEffects =
		this->pCreationFunction()->rEffects();
	for (int k = 0; k < count; k++)
	{
		const int alter = alters[k];
		const bool outTie = this->lpNetworkCache->outTieExists(alter);
		const bool notEgo = alter != ego;
		bool permitted = true; // no change is always permitted
		if (filters)
		{
			permitted = this->lpermitted[alter];
		}
		else if (notEgo)
		{
			permitted = (outTie ? withdrawalPermitted : creationPermitted) &&
				!pStructural->tieValue(ego, alter);
		}
		if (!permitted)
		{
			logits[k] = R_NegInf;
			continue;
		}
		double logit = 0;
		double c = 0;
		if (notEgo)
		{
			// tie withdrawals contribute in the opposite way
			const double sign = outTie ? -1.0 : 1.0;
			for (unsigned i = 0; i < rEvaluationEffects.size(); i++)
			{
				NetworkEffect * pEffect = (NetworkEffect *) rEvaluationEffects[i];
				pEffect->calculateContributions(&alter, 1, &c);
				logit += pEffect->parameter() * (sign * c);
			}
		}
		if (outTie)
		{
			for (unsigned i = 0; i < rEndowmentEffects.size(); i++)
			{
				NetworkEffect * pEffect = (NetworkEffect *) rEndowmentEffects[i];
				pEffect->calculateContributions(&alter, 1, &c);
				logit += pEffect->parameter() * (-c);
			}
		}
		else if (notEgo)
		{
			for (unsigned i = 0; i < rCreationEffects.size(); i++)
			{
				NetworkEffect * pEffect = (NetworkEffect *) rCreationEffects[i];
				pEffect->calculateContributions(&alter, 1, &c);
				logit += pEffect->parameter() * c;
			}
		}
		logits[k] = logit;
	}
	return true;
}

/**
 * Updates the derivatives for effects
 * according to the current miniStep in the chain.
 */
void NetworkVariable::accumulateDerivatives() const
{
	int totalEvaluationEffects = this->pEvaluationFunction()->rEffects().size();
	int totalEndowmentEffects = this->pEndowmentFunction()->rEffects().size();
	int totalCreationEffects = this->pCreationFunction()->rEffects().size();
	int totalEffects =
		totalEvaluationEffects + totalEndowmentEffects + totalCreationEffects;
	Effect * pEffect1;
	Effect * pEffect2;
	double derivative;
	double * product = new double[totalEffects];
	double contribution1 = 0.0;
	double contribution2 = 0.0;

//	Rprintf("%d %d %d\n",totalEvaluationEffects,totalEndowmentEffects,
//		totalEffects);
	for (int effect1 = 0; effect1 < totalEffects; effect1++)
	{
		product[effect1] = 0.0;
		int endowment1 = effect1 - totalEvaluationEffects;
		int creation1 = effect1 - totalEvaluationEffects - totalEndowmentEffects;

		if (effect1 < totalEvaluationEffects)
		{
			pEffect1 = this->pEvaluationFunction()->rEffects()[effect1];
		}
		else if (effect1 < totalEvaluationEffects + totalEndowmentEffects)
		{
			pEffect1 = this->pEndowmentFunction()->rEffects()[endowment1];
		}
		else
		{
			pEffect1 = this->pCreationFunction()->rEffects()[creation1];
		}

		for (int alter = 0; alter < this->m(); alter++)
		{
			//	Rprintf("accum %d %d %d\n", alter, this->lpermitted[alter], this->lego);
			if (this->lpermitted[alter])
			{
				if (effect1 < totalEvaluationEffects)
				{
					product[effect1] +=
						this->levaluationEffectContribution[effect1][alter] *
						this->lprobabilities[alter];
				}
				else if (effect1 < totalEvaluationEffects + totalEndowmentEffects)
				{
					product[effect1] +=
						this->lendowmentEffectContribution[endowment1][alter] *
						this->lprobabilities[alter];
				}
				else
				{
					product[effect1] +=
						this->lcreationEffectContribution[creation1][alter] *
						this->lprobabilities[alter];
				}

				//	Rprintf("%d %d %f\n", alter, effect1, product[effect1]);
			}
		}
		for (int effect2 = effect1; effect2 < totalEffects; effect2++)
		{
			int endowment2 = effect2 - totalEvaluationEffects;
			int creation2 = effect2 - totalEvaluationEffects -
				totalEndowmentEffects;
			derivative = 0.0;

			if (effect2 < totalEvaluationEffects)
			{
				pEffect2 = this->pEvaluationFunction()->rEffects()[effect2];
			}
			else if (effect2 < totalEvaluationEffects + totalEndowmentEffects)
			{
				pEffect2 =
					this->pEndowmentFunction()->rEffects()[endowment2];
			}
			else
			{
				pEffect2 = this->pCreationFunction()->rEffects()[creation2];
			}

			for (int alter = 0; alter < this->m(); alter++)
			{
				if (this->lpermitted[alter])
				{
					if (effect1 < totalEvaluationEffects)
					{
						contribution1 =
							this->levaluationEffectContribution[effect1][alter];
					}
					else if (effect1 <
						totalEvaluationEffects + totalEndowmentEffects)
					{
						contribution1 =
							this->lendowmentEffectContribution[endowment1][alter];
					}
					else
					{
						contribution1 =
							this->lcreationEffectContribution[creation1][alter];
					}

					if (effect2 < totalEvaluationEffects)
					{
						contribution2 =
							this->levaluationEffectContribution[effect2][alter];
					}
					else if (effect2 <
						totalEvaluationEffects + totalEndowmentEffects)
					{
						contribution2 =
							this->lendowmentEffectContribution[endowment2][alter];
					}
					else
					{
						contribution2 =
							this->lcreationEffectContribution[creation2][alter];
					}


					derivative -=
						contribution1 * contribution2 *
						this->lprobabilities[alter];
					// Rprintf("deriv 2 %d %d %d %d %d %f %f %f %f %x %x\n",
					//alter,
					// 	effect1,
					// 	effect2, relativeEffect1, relativeEffect2,
					// 	derivative, contribution1, contribution2,
					// 	//	this->levaluationEffectContribution[effect1][alter],
					// 	//this->levaluationEffectContribution[effect2][alter],
					// 	this->lprobabilities[alter], pEffect1, pEffect2);
				}
			}

			this->pSimulation()->addDerivative(pEffect1->pEffectInfo(),
				pEffect2->pEffectInfo(), derivative);
		}
	}

	for (int effect1 = 0; effect1 < totalEffects; effect1++)
	{
		int endowment1 = effect1 - totalEvaluationEffects;
		int creation1 = effect1 - totalEvaluationEffects - totalEndowmentEffects;

		for (int effect2 = effect1; effect2 < totalEffects; effect2++)
		{
			int endowment2 = effect2 - totalEvaluationEffects;
			int creation2 = effect2 - totalEvaluationEffects -
				totalEndowmentEffects;
			if (effect1 < totalEvaluationEffects)
			{
				pEffect1 = this->pEvaluationFunction()->rEffects()[effect1];
			}
			else if (effect1 < totalEvaluationEffects + totalEndowmentEffects)
			{
				pEffect1 = this->pEndowmentFunction()->rEffects()[endowment1];
			}
			else
			{
				pEffect1 = this->pCreationFunction()->rEffects()[creation1];
			}

			if (effect2 < totalEvaluationEffects)
			{
				pEffect2 = this->pEvaluationFunction()->rEffects()[effect2];
			}
			else if (effect2 < totalEvaluationEffects + totalEndowmentEffects)
			{
				pEffect2 = this->pEndowmentFunction()->rEffects()[endowment2];
			}
			else
			{
				pEffect2 = this->pCreationFunction()->rEffects()[creation2];
			}

			this->pSimulation()->addDerivative(pEffect1->pEffectInfo(),
				pEffect2->pEffectInfo(), product[effect1] * product[effect2]);
		}
	}

	delete [] product;
}

//	Rprintf("deriv %f\n", derivative;



/**
 * Returns whether applying the given ministep on the current state of this
 * variable would be valid with respect to all constraints. One can disable
 * the checking of up-only and down-only conditions.
 */
bool NetworkVariable::validMiniStep(const MiniStep * pMiniStep,
	bool checkUpOnlyDownOnlyConditions) const
{
	bool valid = DependentVariable::validMiniStep(pMiniStep);

	if (valid && !pMiniStep->diagonal())
	{
		NetworkLongitudinalData * pData =
			(NetworkLongitudinalData *) this->pData();
		const NetworkChange * pNetworkChange =
			dynamic_cast<const NetworkChange *>(pMiniStep);
		int i = pNetworkChange->ego();
		int j = pNetworkChange->alter();

		if (this->lpNetwork->tieValue(i, j))
		{
			if (checkUpOnlyDownOnlyConditions)
			{
				valid = !pData->upOnly(this->period());
			}
		}
		else
		{
			if (checkUpOnlyDownOnlyConditions)
			{
				valid = !pData->downOnly(this->period());
			}

			valid &= this->lpNetwork->outDegree(i) < pData->maxDegree() &&
				this->pReceivers()->active(j);
		}

		if (valid)
		{
			valid = !pData->structural(i, j, this->period());
		}

		// The filters may add some more conditions.

		for (unsigned i = 0;
			i < this->lpermittedChangeFilters.size() && valid;
			i++)
		{
			PermittedChangeFilter * pFilter = this->lpermittedChangeFilters[i];
			valid = pFilter->validMiniStep(pNetworkChange);
		}
	}

	return valid;
}


/**
 * Generates a random ministep for the given ego.
 */
MiniStep * NetworkVariable::randomMiniStep(int ego)
{
	this->pSimulation()->pCache()->initialize(ego);
	this->lego = ego;
	this->calculateTieFlipProbabilities();

	int m = 0;
	if (this->oneModeNetwork())
	{
		m = this->m();
	}
	else
	{
		m = this->m() + 1;
	}
	int alter = nextIntWithProbabilities(m, this->lprobabilities);

	MiniStep * pMiniStep =
		new NetworkChange(this->lpData, ego, alter,
			this->diagonalMiniStep(ego, alter));
	pMiniStep->logChoiceProbability(log(this->lprobabilities[alter]));

	return pMiniStep;
}


/**
 * Returns if the observed value for the option of the given ministep
 * is missing at either end of the period.
 */
bool NetworkVariable::missing(const MiniStep * pMiniStep) const
{
	const NetworkChange * pNetworkChange =
		dynamic_cast<const NetworkChange *>(pMiniStep);

	return this->lpData->missing(pNetworkChange->ego(),
		pNetworkChange->alter(),
		this->period()) ||
		this->lpData->missing(pNetworkChange->ego(),
			pNetworkChange->alter(),
			this->period() + 1);
}

/**
 * Returns if the given ministep is structurally determined in the period.
 */
bool NetworkVariable::structural(const MiniStep * pMiniStep) const
{
	const NetworkChange * pNetworkChange =
		dynamic_cast<const NetworkChange *>(pMiniStep);
	return !pMiniStep->diagonal() &&
		this->lpData->structural(pNetworkChange->ego(),
			pNetworkChange->alter(),
			this->period());
}


// ----------------------------------------------------------------------------
// Section: Properties
// ----------------------------------------------------------------------------

/**
 * Returns if this is a network variable.
 */
bool NetworkVariable::networkVariable() const
{
	return true;
}

/**
 * Returns if this is a symmetric network variable.
 */
bool NetworkVariable::symmetric() const
{
	const OneModeNetworkLongitudinalData * pData =
		dynamic_cast<const OneModeNetworkLongitudinalData *>(this->lpData);
	if (pData)
	{
		return pData->symmetric();
	}
	else
	{
		return false;
	}
}

/**
 * Returns if there are any constraints on the permitted changes of this
 * variable.
 */
bool NetworkVariable::constrained() const
{
	return DependentVariable::constrained() ||
		!this->lpermittedChangeFilters.empty();
}

/**
 * Returns the value of the alter in the current step. Only used for model type
 * B with symmetric networks; and for model type DOUBLESTEP
 */
int NetworkVariable::alter() const
{
//	Rprintf("in net %d\n", this->lalter);
	return this->lalter;
}

/**
 * Returns whether this is a diagonal step, for non-symmetric cases only
 */
bool NetworkVariable::diagonalMiniStep(int ego, int alter) const
{
	return (!this->oneModeNetwork() && alter == this->m()) ||
		(this->oneModeNetwork() && ego == alter);
}

void NetworkVariable::initializeSetting() {
	NetworkLongitudinalData * pNetworkData =
		dynamic_cast<NetworkLongitudinalData *>(this->pData());
	Setting* setting = lsettings[stepType()];
	string covariateName = pNetworkData->rSettingNames().at(this->stepType()).getCovarName();
	if (pSimulation()->pData()->pConstantDyadicCovariate(covariateName)) {
		setting->initDyadicSetting(
				pSimulation()->pData()->pConstantDyadicCovariate(covariateName)->rRowValues(
					ego()), ego());
	}
	if (pSimulation()->pData()->pChangingDyadicCovariate(covariateName)) {
		setting->initDyadicSetting(
				pSimulation()->pData()->pChangingDyadicCovariate(covariateName)->rRowValues(
					ego(), period()), ego());
	}
	setting->initSetting(ego());
}

const Setting * NetworkVariable::setting(int i) const {
	if (i >= numberSettings()) return 0;
	return lsettings[i];
}

}
