/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: BehaviorVariable.cpp
 *
 * Description: This file contains the implementation of the
 * BehaviorVariable class.
 *****************************************************************************/
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <utility>
#include <vector>
#include <string>
#include <stdexcept>
#include <R_ext/Print.h>
#include <R_ext/Arith.h>
#include <R_ext/Error.h>
#include "utils/FastMath.h"
#include "data/ActorSet.h"
#include "utils/Random.h"
#include "utils/Utils.h"
#include <Rinternals.h>
#include "BehaviorVariable.h"
#include "data/BehaviorLongitudinalData.h"
#include "model/EpochSimulation.h"
#include "model/tables/Cache.h"
#include "DependentVariable.h"
#include "model/Model.h"
#include "model/effects/BehaviorEffect.h"
#include "model/EffectInfo.h"
#include "model/SimulationActorSet.h"
#include "model/ml/Chain.h"
#include "model/ml/MiniStep.h"
#include "model/ml/BehaviorChange.h"

using namespace std;

namespace siena
{

/**
 * Creates a new behavior variable for the given observed data.
 * @param pModel the owner model of this variable
 */
BehaviorVariable::BehaviorVariable(BehaviorLongitudinalData * pData,
	EpochSimulation * pSimulation) :
		DependentVariable(pData->name(),
			pData->pActorSet(),
			pSimulation)
{
	this->lpData = pData;
	this->lvalues = new int[this->n()];
	this->levaluationEffectContribution = new double * [3];
	this->lendowmentEffectContribution = new double * [3];
	this->lcreationEffectContribution = new double * [3];
	this->lprobabilities = new double[3];

	for (int i = 0; i < 3; i++)
	{
		this->levaluationEffectContribution[i] =
			new double[pSimulation->pModel()->rEvaluationEffects(pData->name()).size()];
		this->lendowmentEffectContribution[i] =
			new double[pSimulation->pModel()->rEndowmentEffects(pData->name()).size()];
		this->lcreationEffectContribution[i] =
			new double[pSimulation->pModel()->rCreationEffects(pData->name()).size()];
		this->lprobabilities[i] = 0;
	}

	this->lbehaviorModelType = BehaviorModelType(pData->behModelType());
	this->lego = 0;
	this->lupPossible = true;
	this->ldownPossible = true;
}


/**
 * Deallocates this variable object.
 */
BehaviorVariable::~BehaviorVariable()
{
	delete[] this->lvalues;

	this->lpData = 0;
	this->lvalues = 0;
	delete[] this->lprobabilities;
	// Delete arrays of contributions

	for (int i = 0; i < 3; i++)
	{
		delete[] this->levaluationEffectContribution[i];
		delete[] this->lendowmentEffectContribution[i];
		delete[] this->lcreationEffectContribution[i];
	}

	delete[] this->levaluationEffectContribution;
	delete[] this->lendowmentEffectContribution;
	delete[] this->lcreationEffectContribution;

	this->levaluationEffectContribution = 0;
	this->lendowmentEffectContribution = 0;
	this->lcreationEffectContribution = 0;
	this->lprobabilities = 0;

	// no need to delete lpChangeContribution since this is
	// handled by the MiniStep
}


// ----------------------------------------------------------------------------
// Section: Accessors
// ----------------------------------------------------------------------------

/**
 * Returns the second dimension of this variable, namely, how many values
 * correspond to each actor. This number is 1 for behavior variables.
 */
int BehaviorVariable::m() const
{
	return 1;
}


/**
 * Returns the longitudinal data object this variable is based on.
 */
LongitudinalData * BehaviorVariable::pData() const
{
	return this->lpData;
}


/**
 * Returns if the observed start value of the given actor is missing
 * for the current period.
 */
bool BehaviorVariable::missingStartValue(int actor) const
{
	return this->lpData->missing(this->period(), actor);
}


/**
 * Returns the current value on this behavior for the given actor.
 */
int BehaviorVariable::value(int actor) const
{
	return this->lvalues[actor];
}


/**
 * Stores the current value on this behavior for the given actor.
 */
void BehaviorVariable::value(int actor, int newValue)
{
	this->lvalues[actor] = newValue;
	this->lmodificationCount++;
}


/**
 * Returns the current value on this behavior for the given actor, which is
 * centered around the overall mean of the observed values.
 */
double BehaviorVariable::centeredValue(int actor) const
{
	return this->lvalues[actor] - this->lpData->overallMean();
}


/**
 * Returns if the behavior is structurally determined for the given actor
 * at the current period.
 */
bool BehaviorVariable::structural(int actor) const
{
	return this->lpData->structural(this->period(), actor);
}


/**
 * Returns the centered similarity of the given actors.
 */
double BehaviorVariable::similarity(int i, int j) const
{
	return this->lpData->similarity(this->lvalues[i], this->lvalues[j]);
}


/**
 * Returns the array of current values for this behavior variable.
 */
const int * BehaviorVariable::values() const
{
	return this->lvalues;
}


/**
 * Returns the range of observed values for this behavior variable.
 */
int BehaviorVariable::range() const
{
	return this->lpData->range();
}

/**
 * Returns the similarity mean for this behavior variable.
 */
double BehaviorVariable::similarityMean() const
{
	return this->lpData->similarityMean();
}

/**
 * Sets the model type.
 */
void BehaviorVariable::behaviorModelType(int type)
{
	this->lbehaviorModelType = BehaviorModelType(type);
}

/**
 * Returns the model type.
 */
BehaviorModelType BehaviorVariable::behaviorModelType() const
{
	return this->lbehaviorModelType;
}

/**
 * Returns whether the model type is absorb.
 */

bool BehaviorVariable::behaviorModelTypeABSORB() const
{
	return (this->lbehaviorModelType == ABSORB);
}



// ----------------------------------------------------------------------------
// Section: Initialization at the beginning of a period
// ----------------------------------------------------------------------------

/**
 * Initializes this variable as of the beginning of the given period.
 */
void BehaviorVariable::initialize(int period)
{
	DependentVariable::initialize(period);

	// Copy the values from the corresponding observation.

	for (int i = 0; i < this->n(); i++)
	{
		this->lvalues[i] = this->lpData->value(period, i);
	}
	this->lmodificationCount++;

	this->behaviorModelType(this->lpData->behModelType());
}


// ----------------------------------------------------------------------------
// Section: Composition change
// ----------------------------------------------------------------------------

/**
 * Sets leavers values back to the value at the start of the simulation.
 */
void BehaviorVariable::setLeaverBack(const SimulationActorSet * pActorSet,
	int actor)
{
	if (pActorSet == this->pActorSet())
	{
		// Reset the value of the given actor to the value at the start
		// (this was done n times in a loop over the actors)

		this->lvalues[actor] = this->lpData->value(this->period(), actor);
		this->lmodificationCount++;
	}
}


// ----------------------------------------------------------------------------
// Section: Changing the behavior variable
// ----------------------------------------------------------------------------

/**
 * Simulates a change of the behavior according to the choice of the given
 * actor.
 */
void BehaviorVariable::makeChange(int actor)
{
	this->lego = actor;
	this->calculateProbabilities(actor);

	// Choose the change
	int difference = nextIntWithProbabilities(3, this->lprobabilities) - 1;

	if (difference < -1)
	{
		difference = -1;
	}
	else if (difference > 1)
	{
		difference = 1;
	}

	if (this->pSimulation()->needScores())
	{
		this->accumulateScores(difference + 1,
			this->lupPossible,
			this->ldownPossible);
	}
	if (this->pSimulation()->needDerivatives())
	{
		this->accumulateDerivatives(); // ABC
	}

	if (this->pSimulation()->pModel()->needChain())
	{
		// insert ministep in chain
		BehaviorChange * pMiniStep =
			new BehaviorChange(this->lpData, actor, difference);
		if (this->pSimulation()->pModel()->needChangeContributions())
		{
			pMiniStep->changeContributions(lpChangeContribution);
		}
		this->pSimulation()->pChain()->insertBefore(pMiniStep,
			this->pSimulation()->pChain()->pLast());
		pMiniStep->logChoiceProbability(log(this->lprobabilities[difference
					+ 1]));
	}
	// Make the change

	if (difference != 0)
	{
		int oldValue = this->lvalues[actor];

		// Make the change
		this->lvalues[actor] += difference;
		this->lmodificationCount++;

		// Update the distance from the observed data at the beginning of the
		// period. Actors with missing values at any of the endpoints of the
		// period don't contribute to the distance

		if (!this->lpData->missing(this->period(), actor) &&
			!this->lpData->missing(this->period() + 1, actor))
		{
			int observedValue = this->lpData->value(this->period(), actor);
			this->simulatedDistance(this->simulatedDistance() +
				std::abs(this->lvalues[actor] - observedValue) -
				std::abs(oldValue - observedValue));
		}
	}
	this->successfulChange(true);
}


/**
 * Calculates the probabilities of each possible change.
 */
void BehaviorVariable::calculateProbabilities(int actor)
{
	double maxValue = 0.0; // used to be R_NegInf, but always there is a 0

	this->preprocessEgo();
	this->lupPossible = true;
	this->ldownPossible = true;
	int currentValue = this->lvalues[actor];
	bool ismax = (currentValue >= this->lpData->max());
	bool ismin = (currentValue <= this->lpData->min());

	unsigned evaluationEffectCount = this->pEvaluationFunction()->rEffects().size();
	unsigned endowmentEffectCount = this->pEndowmentFunction()->rEffects().size();
	unsigned creationEffectCount = this->pCreationFunction()->rEffects().size();

	// initialize for later use!
	for (unsigned i = 0; i < evaluationEffectCount; i++)
	{
		this->levaluationEffectContribution[1][i] =	0;
	}
	for (unsigned i = 0; i < endowmentEffectCount; i++)
	{
		this->lendowmentEffectContribution[1][i] =	0;
		this->lendowmentEffectContribution[2][i] = 	0;
	}

	for (unsigned i = 0; i < creationEffectCount; i++)
	{
		for (int j = 0; j < 3; j++)
		{
			this->lcreationEffectContribution[j][i] = 0;
		}
	}

	if (this->pSimulation()->pModel()->needChangeContributions())
	{
		this->lpChangeContribution = new map<const EffectInfo *, vector<double> >();
		for (unsigned i = 0; i < evaluationEffectCount; i++)
		{
			vector<double> vec(3,0);
			this->lpChangeContribution->insert(make_pair(this->pEvaluationFunction()->rEffects()[i]->pEffectInfo(), vec));
		}
		for (unsigned i = 0; i < endowmentEffectCount; i++)
		{
			vector<double> vec(3,0);
			this->lpChangeContribution->insert(make_pair(this->pEndowmentFunction()->rEffects()[i]->pEffectInfo(), vec));
		}
		for (unsigned i = 0; i < creationEffectCount; i++)
		{
			vector<double> vec(3,0);
			this->lpChangeContribution->insert(make_pair(this->pCreationFunction()->rEffects()[i]->pEffectInfo(), vec));
		}
	}

	// Calculate the objective function for downward change.
	// Defer exp until we can subtract the largest to avoid overflow.
	if (ismin || this->lpData->upOnly(this->period()))
	{
		this->lprobabilities[0] = 0;
		this->ldownPossible = false;
		for (unsigned i = 0; i < pEvaluationFunction()->rEffects().size(); i++)
		{
			this->levaluationEffectContribution[0][i] =	R_NaN;
		}
		for (unsigned i = 0; i < pEndowmentFunction()->rEffects().size(); i++)
		{
			this->lendowmentEffectContribution[0][i] =  R_NaN;
		}

		for (unsigned i = 0;
			i < this->pCreationFunction()->rEffects().size();
			i++)
		{
			this->lcreationEffectContribution[0][i] = R_NaN;
		}
	}
	else
	{
		this->lprobabilities[0] =
			this->totalEvaluationContribution(actor, -1) +
				this->totalEndowmentContribution(actor, -1);
		maxValue = max(maxValue, this->lprobabilities[0]);
	}

	// No change means zero contribution, but exp(0) = 1
	this->lprobabilities[1] = 0;

	// Calculate the objective function for upward change
	if (ismax || this->lpData->downOnly(this->period()))
	{
		this->lprobabilities[2] = 0;
		this->lupPossible = false;
		for (unsigned i = 0; i < pEvaluationFunction()->rEffects().size(); i++)
		{
			this->levaluationEffectContribution[2][i] =	R_NaN;
		}
		for (unsigned i = 0; i < pEndowmentFunction()->rEffects().size(); i++)
		{
			this->lendowmentEffectContribution[2][i] = R_NaN;
		}
		for (unsigned i = 0;
				i < this->pCreationFunction()->rEffects().size();
				i++)
		{
			this->lcreationEffectContribution[2][i] = R_NaN;
		}
	}
	else
	{
		this->lprobabilities[2] =
			this->totalEvaluationContribution(actor, 1) +
				this->totalCreationContribution(actor, 1);
		maxValue = max(maxValue, this->lprobabilities[2]);
	}

		// turn objective function values into probabilities
	if (this->ldownPossible)
	{
		this->lprobabilities[0] = fastExp(this->lprobabilities[0] - maxValue);
	}
	if (this->lupPossible)
	{
		this->lprobabilities[2] = fastExp(this->lprobabilities[2] - maxValue);
	}
	this->lprobabilities[1]  = fastExp(-maxValue);

	double sum = 0;
	if ((this->behaviorModelTypeABSORB()) && (ismin || ismax))
	{
		if (ismin)
		{
			sum = 2 * this->lprobabilities[1] + this->lprobabilities[2];
			this->lprobabilities[1] = 2 * this->lprobabilities[1]/sum;
			this->lprobabilities[2] /= sum;
		}
		else
		{
			sum = 2 * this->lprobabilities[1] + this->lprobabilities[0];
			this->lprobabilities[1] = 2 * this->lprobabilities[1]/sum;
			this->lprobabilities[0] /= sum;
		}
	}
	else
	{
		sum = this->lprobabilities[0] + this->lprobabilities[1] +
							this->lprobabilities[2];
	}
	if (!(sum > 0) || !std::isfinite(sum))
	{
		// (no Rprintf: this may run on a worker thread)
		throw std::runtime_error(this->probabilityFailureMessage(actor, sum));
	}
	if (!((this->behaviorModelTypeABSORB()) && (ismin || ismax)))
	{
		this->lprobabilities[0] /= sum;
		this->lprobabilities[1] /= sum;
		this->lprobabilities[2] /= sum;
	}
}


namespace
{
// a number for users: 1.2e+05, -3.4, nan, inf
string behaviorNumberText(double x)
{
	char buffer[32];
	snprintf(buffer, sizeof(buffer), "%.3g", x);
	return buffer;
}
}

/**
 * The message when the probabilities of the behavior changes of the given
 * actor are not finite (calculateProbabilities). Uses the contributions that
 * calculateProbabilities stored per effect (evaluation and endowment for
 * down, evaluation and creation for up) to name the effect responsible: a
 * parameter that is not finite, an effect whose contribution is not finite,
 * or the effect with the largest parameter * contribution. Also lists the
 * parameters of this variable that are largest in absolute value.
 */
std::string BehaviorVariable::probabilityFailureMessage(int actor,
	double sum) const
{
	const char * types[3] = {"eval", "endow", "creation"};
	const vector<Effect *> * effects[3] = {
		&this->pEvaluationFunction()->rEffects(),
		&this->pEndowmentFunction()->rEffects(),
		&this->pCreationFunction()->rEffects()};
	double ** stored[3] = {this->levaluationEffectContribution,
		this->lendowmentEffectContribution, this->lcreationEffectContribution};
	// the changes (0 down, 2 up) each function contributes to
	bool down[3] = {this->ldownPossible, this->ldownPossible, false};
	bool up[3] = {this->lupPossible, false, this->lupPossible};

	string cause;
	string worstLabel;
	double worstValue = 0;
	vector<pair<double, string> > parameters;
	for (int t = 0; t < 3; t++)
	{
		for (unsigned i = 0; i < effects[t]->size(); i++)
		{
			Effect * pEffect = (*effects[t])[i];
			double parameter = pEffect->parameter();
			const EffectInfo * pInfo = pEffect->pEffectInfo();
			string label = "'" + pInfo->effectName();
			if (!pInfo->interactionName1().empty())
			{
				label += " " + pInfo->interactionName1();
			}
			label += "'";
			if (t > 0)
			{
				label += " (" + string(types[t]) + ")";
			}
			parameters.push_back(make_pair(parameter, label));
			if (!cause.empty())
			{
				continue;
			}
			if (!std::isfinite(parameter))
			{
				cause = "the parameter of effect " + label + " is " +
					behaviorNumberText(parameter);
				continue;
			}
			for (int d = 0; d <= 2 && cause.empty(); d += 2)
			{
				if (!(d == 0 ? down[t] : up[t]))
				{
					continue;
				}
				double c = stored[t][d][i];
				const char * change = (d == 0) ? "a decrease" : "an increase";
				if (!std::isfinite(c))
				{
					cause = "effect " + label + " gives " + behaviorNumberText(c) +
						" for " + change + " (check its data and parameter, "
						"e.g. a covariate)";
				}
				else if (std::fabs(parameter * c) > worstValue)
				{
					worstValue = std::fabs(parameter * c);
					worstLabel = label + " (parameter " +
						behaviorNumberText(parameter) + ", statistic " +
						behaviorNumberText(c) + " for " + change + ")";
				}
			}
		}
	}
	if (cause.empty())
	{
		cause = "parameter x statistic is too large; largest for " +
			(worstLabel.empty() ? string("no effect") : worstLabel);
	}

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
			behaviorNumberText(parameters[i].first);
	}

	// (kept short: R truncates error messages at warning.length, 1000 by
	// default)
	return "\nBehavior '" + this->name() + "', actor " +
		to_string(actor + 1) + ", period " + to_string(this->period() + 1) +
		": the probabilities of the behavior changes cannot be computed, "
		"because " + cause + ".\nUsually the estimation diverged: the data "
		"contain too little information about an effect (almost no variation, "
		"nearly the same as other effects, or its statistic at its minimum or "
		"maximum).\nLargest parameters now: " + largest + ".\nTry: remove this "
		"effect (or effects like it); start from a simpler model (prevAns); or "
		"a smaller firstg in sienaAlgorithmCreate.\n(total probability " +
		behaviorNumberText(sum) + ")";
}

/**
 * Returns the total contribution of all effects in the evaluation function if
 * the behavior of the given actor is changed by the given amount.
 */
double BehaviorVariable::totalEvaluationContribution(int actor,
	int difference) const
{
	double contribution = 0;
	const Function * pFunction = this->pEvaluationFunction();

	for (unsigned i = 0; i < pFunction->rEffects().size(); i++)
	{
		BehaviorEffect * pEffect = (BehaviorEffect *) pFunction->rEffects()[i];
		double thisContribution =
			pEffect->calculateChangeContribution(actor, difference);
		if (this->pSimulation()->pModel()->needChangeContributions())
		{
			(* this->lpChangeContribution)[pEffect->pEffectInfo()]
				.at(difference + 1) = thisContribution;
		}
		this->levaluationEffectContribution[difference + 1][i] =
			thisContribution;
		contribution += pEffect->parameter() * thisContribution;
	}
	return contribution;
}

double BehaviorVariable::totalEndowmentContribution(int actor,
	int difference) const
{
	double contribution = 0;
	const Function * pFunction = this->pEndowmentFunction();

	for (unsigned i = 0; i < pFunction->rEffects().size(); i++)
	{
		BehaviorEffect * pEffect = (BehaviorEffect *) pFunction->rEffects()[i];
		double thisContribution =
			pEffect->calculateChangeContribution(actor, difference);
		if (this->pSimulation()->pModel()->needChangeContributions())
		{
			(* this->lpChangeContribution)[pEffect->pEffectInfo()]
				.at(difference + 1) = thisContribution;
		}
		this->lendowmentEffectContribution[difference + 1][i] =
			thisContribution;
		contribution += pEffect->parameter() * thisContribution;
	}

	return contribution;
}


/**
 * Returns the total contribution of all effects in the tie creation function
 * if the behavior of the given actor is changed by the given amount.
 */
double BehaviorVariable::totalCreationContribution(int actor,
	int difference) const
{
	double contribution = 0;
	const Function * pFunction = this->pCreationFunction();

	for (unsigned i = 0; i < pFunction->rEffects().size(); i++)
	{
		BehaviorEffect * pEffect = (BehaviorEffect *) pFunction->rEffects()[i];
		double thisContribution =
			pEffect->calculateChangeContribution(actor, difference);
		if (this->pSimulation()->pModel()->needChangeContributions())
		{
			(* this->lpChangeContribution)[pEffect->pEffectInfo()]
				.at(difference + 1) = thisContribution;
		}
		this->lcreationEffectContribution[difference + 1][i] = thisContribution;
		contribution += pEffect->parameter() * thisContribution;
	}

	return contribution;
}


/**
 * Updates the scores for effects according
 * to the current step in the simulation.
 * This function is called with arguments difference = 0, 1, 2.
 * 1 means no change.
 */
void BehaviorVariable::accumulateScores(int difference,
	bool upPossible, bool downPossible) const
{
	for (unsigned i = 0;
		i < this->pEvaluationFunction()->rEffects().size();
		i++)
	{
		Effect * pEffect = this->pEvaluationFunction()->rEffects()[i];
		double score = this->levaluationEffectContribution[difference][i];
		if (upPossible)
		{
			score -=
				this->levaluationEffectContribution[2][i] *
				this->lprobabilities[2];
		}

		if (downPossible)
		{
			score -=
				this->levaluationEffectContribution[0][i] *
				this->lprobabilities[0];
		}

		this->pSimulation()->score(pEffect->pEffectInfo(),
			this->pSimulation()->score(pEffect->pEffectInfo()) + score);
		if (R_IsNaN(score))
		{
			throw std::runtime_error("nan in accumulateScores1");
		}
	}

	for (unsigned i = 0;
		i < this->pEndowmentFunction()->rEffects().size();
		i++)
	{
		Effect * pEffect = this->pEndowmentFunction()->rEffects()[i];
		double score = 0;

		// if difference is 1, no change so contribution is 0.
		if (difference == 0)
		{
			score = this->lendowmentEffectContribution[difference][i];
		}

		if (downPossible)
		{
			score -=
				this->lendowmentEffectContribution[0][i] *
					this->lprobabilities[0];

		}
		if (R_IsNaN(score))
		{
			throw std::runtime_error("nan in accumulateScores2");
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

		// if difference is 1, no change so contribution is 0.
		if (difference == 2)
		{
			score = this->lcreationEffectContribution[difference][i];
		}

		if (upPossible)
		{
			score -=
				this->lcreationEffectContribution[2][i] *
					this->lprobabilities[2];
		}

		if (R_IsNaN(score))
		{
			throw std::runtime_error("nan in accumulateScores3");
		}

		this->pSimulation()->score(pEffect->pEffectInfo(),
			this->pSimulation()->score(pEffect->pEffectInfo()) + score);
	}
}

/**
 * This method does some preprocessing to enable subsequent queries regarding
 * the current ego.
 */
void BehaviorVariable::preprocessEgo()
{
	// Let the effects do their preprocessing.

	this->preprocessEffects(this->pEvaluationFunction());
	this->preprocessEffects(this->pEndowmentFunction());
	this->preprocessEffects(this->pCreationFunction());
}


/**
 * This method does some preprocessing for each effect in the given function
 * to enable subsequent queries regarding the current ego.
 */
void BehaviorVariable::preprocessEffects(const Function * pFunction)
{
	for (unsigned i = 0; i < pFunction->rEffects().size(); i++)
	{
		BehaviorEffect * pEffect =
			(BehaviorEffect *) pFunction->rEffects()[i];
		pEffect->preprocessEgo(this->lego);
	}
}


// ----------------------------------------------------------------------------
// Section: Maximum likelihood related methods
// ----------------------------------------------------------------------------

/**
 * Calculates the probability of the given ministep assuming that the
 * ego of the ministep will change this variable.
 */
double BehaviorVariable::probability(MiniStep * pMiniStep)
{
	// Initialize the cache object for the current ego
	this->pSimulation()->pCache()->initialize(pMiniStep->ego());

	BehaviorChange * pBehaviorChange =
		static_cast<BehaviorChange *>(pMiniStep);

	if (pBehaviorChange->difference() < -1 ||
		pBehaviorChange->difference() > 1)
	{
		throw invalid_argument("MiniStep difference out of range [-1,1].");
	}

	this->calculateProbabilities(pMiniStep->ego());
	if (this->pSimulation()->needScores())
	{
		this->accumulateScores(pBehaviorChange->difference() + 1,
				this->lupPossible, this->ldownPossible);
	}
	if (this->pSimulation()->needDerivatives())
	{
		this->accumulateDerivatives();
	}
	return this->lprobabilities[pBehaviorChange->difference() + 1];
}

/**
 * Updates the derivatives for effects
 * according to the current miniStep in the chain.
 */
void BehaviorVariable::accumulateDerivatives() const
{
	// All effects in one list: evaluation, endowment, creation. For each the
	// contributions to a decrease (evaluation and endowment) and to an
	// increase (evaluation and creation).
	const vector<Effect *> & rEvaluation = this->pEvaluationFunction()->rEffects();
	const vector<Effect *> & rEndowment = this->pEndowmentFunction()->rEffects();
	const vector<Effect *> & rCreation = this->pCreationFunction()->rEffects();
	int totalEffects = rEvaluation.size() + rEndowment.size() + rCreation.size();
	vector<const EffectInfo *> infos(totalEffects);
	vector<const double *> down(totalEffects, nullptr);
	vector<const double *> up(totalEffects, nullptr);
	int k = 0;
	for (unsigned i = 0; i < rEvaluation.size(); i++, k++)
	{
		infos[k] = rEvaluation[i]->pEffectInfo();
		down[k] = &this->levaluationEffectContribution[0][i];
		up[k] = &this->levaluationEffectContribution[2][i];
	}
	for (unsigned i = 0; i < rEndowment.size(); i++, k++)
	{
		infos[k] = rEndowment[i]->pEffectInfo();
		down[k] = &this->lendowmentEffectContribution[0][i];
	}
	for (unsigned i = 0; i < rCreation.size(); i++, k++)
	{
		infos[k] = rCreation[i]->pEffectInfo();
		up[k] = &this->lcreationEffectContribution[2][i];
	}
	const bool upPossible = this->lupPossible;
	const bool downPossible = this->ldownPossible;

	// The expected contribution of each effect.
	vector<double> product(totalEffects, 0.0);
	for (int e = 0; e < totalEffects; e++)
	{
		if (upPossible && up[e])
		{
			product[e] += *up[e] * this->lprobabilities[2];
		}
		if (downPossible && down[e])
		{
			product[e] += *down[e] * this->lprobabilities[0];
		}
		if (R_IsNaN(product[e]) && onRThread())
		{
			Rprintf("accumulateDerivatives: effect %d is NaN\n", e + 1);
		}
	}

	// Each pair gets minus the expected product of the contributions, plus
	// the product of the expected contributions. (Two loops over the pairs
	// before; addDerivative adds per pair, so the order is the same.)
	for (int e1 = 0; e1 < totalEffects; e1++)
	{
		for (int e2 = e1; e2 < totalEffects; e2++)
		{
			double derivative = 0.0;
			if (downPossible && down[e1] && down[e2])
			{
				derivative -= *down[e1] * *down[e2] * this->lprobabilities[0];
			}
			if (upPossible && up[e1] && up[e2])
			{
				derivative -= *up[e1] * *up[e2] * this->lprobabilities[2];
			}
			this->pSimulation()->addDerivative(infos[e1], infos[e2], derivative);
			this->pSimulation()->addDerivative(infos[e1], infos[e2],
				product[e1] * product[e2]);
		}
	}
}
/**
 * Returns whether applying the given ministep on the current state of this
 * variable would be valid with respect to all constraints. One can disable
 * the checking of up-only and down-only conditions.
 */
bool BehaviorVariable::validMiniStep(const MiniStep * pMiniStep,
	bool checkUpOnlyDownOnlyConditions) const
{
	bool valid = DependentVariable::validMiniStep(pMiniStep);

	if (valid && !pMiniStep->diagonal())
	{
		const BehaviorChange * pBehaviorChange =
			static_cast<const BehaviorChange *>(pMiniStep);
		int i = pMiniStep->ego();
		int d = pBehaviorChange->difference();
		int newValue = this->lvalues[i] + d;

		if (newValue < this->lpData->min() || newValue > this->lpData->max())
		{
			valid = false;
		}
		else if (checkUpOnlyDownOnlyConditions &&
			d > 0 &&
			this->lpData->downOnly(this->period()))
		{
			valid = false;
		}
		else if (checkUpOnlyDownOnlyConditions &&
			d < 0 &&
			this->lpData->upOnly(this->period()))
		{
			valid = false;
		}
		else
		{
			valid = !this->lpData->structural(this->period(), i);
		}
	}

	return valid;
}


/**
 * Generates a random ministep for the given ego.
 */
MiniStep * BehaviorVariable::randomMiniStep(int ego)
{
	this->pSimulation()->pCache()->initialize(ego);
	this->calculateProbabilities(ego);
	int difference = nextIntWithProbabilities(3, this->lprobabilities) - 1;
	BehaviorChange * pMiniStep =
		new BehaviorChange(this->lpData, ego, difference);
	pMiniStep->logChoiceProbability(log(this->lprobabilities[difference + 1]));
	return pMiniStep;
}


/**
 * Returns if the observed value for the option of the given ministep
 * is missing at either end of the period.
 */
bool BehaviorVariable::missing(const MiniStep * pMiniStep) const
{
	return this->lpData->missing(this->period(), pMiniStep->ego()) ||
		this->lpData->missing(this->period() + 1, pMiniStep->ego());
}

/**
 * Returns if the given ministep is structurally determined in the period.
 */
bool BehaviorVariable::structural(const MiniStep * pMiniStep) const
{
	return this->lpData->structural(this->period(), pMiniStep->ego());
}



// ----------------------------------------------------------------------------
// Section: Properties
// ----------------------------------------------------------------------------

/**
 * Returns if this is a behavior variable.
 */
bool BehaviorVariable::behaviorVariable() const
{
	return true;
}

}
