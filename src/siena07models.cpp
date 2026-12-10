/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: siena07models.cpp
 *
 * Description: This module contains routines to interface with R,
 * running simulation models. Routines in this file are
 * visible from R.
 *****************************************************************************/
/**
 * @file
 * Runs simulations.
 */


#include <stdexcept>
#include <memory>
#include <vector>
#include <cstring>
#include <cstdint>
#include <algorithm>
#include <string>
#include <system_error>
#include <atomic>
#include <mutex>
#include <thread>
#include <functional>
#include "siena07models.h"
#include "siena07internals.h"
#include "siena07utilities.h"
#include "data/Data.h"
#include "data/LongitudinalData.h"
#include "model/EffectInfo.h"
#include "model/Model.h"
#include "model/State.h"
#include "model/StatisticCalculator.h"
#include "utils/Random.h"
#include "model/EpochSimulation.h"
#include "model/variables/BehaviorVariable.h"
#include "model/variables/NetworkVariable.h"
#include "model/variables/ContinuousVariable.h"
#include "model/effects/NetworkEffect.h"
#include "model/effects/BehaviorEffect.h"
#include "model/Function.h"
#include "model/tables/Cache.h"
#include "data/BehaviorLongitudinalData.h"
#include <cmath>
#include "network/Network.h"
#include "network/TieIterator.h"
#include "model/ml/MLSimulation.h"
#include "model/ml/Chain.h"
#include "model/ml/MiniStep.h"
#include "model/ml/NetworkChange.h"
#include "model/ml/BehaviorChange.h"
#include <R_ext/Error.h>
#include <R_ext/Random.h>
#include <Rinternals.h>



using namespace std;
using namespace siena;

/**
 * Convert an inter SEXP to c int. If the R value isNull, return the default value.
 */
static int sexp_to_int(SEXP value, int def) {
	if (!Rf_isNull(value))
	{
		return Rf_asInteger(value);
	}
	return def;
}

namespace
{
// A simulated dependent variable at the end of one period, held in C++ while
// worker threads run: an edge list (ego, alter, value; 1-based) for a
// network, the values for a behaviour or continuous variable.
struct SimulatedValues
{
	enum Kind { EDGES, INTEGERS, REALS } kind;
	vector<int> ints;
	vector<double> reals;
};

void copySimulatedValues(EpochSimulation * pSimulation,
	vector<SimulatedValues> * pValues)
{
	const vector<DependentVariable *> & rVariables =
		pSimulation->rVariables();
	const vector<ContinuousVariable *> & rContinuous =
		pSimulation->rContinuousVariables();
	pValues->assign(rVariables.size() + rContinuous.size(), SimulatedValues());
	for (unsigned i = 0; i < rVariables.size(); i++)
	{
		SimulatedValues & v = (*pValues)[i];
		NetworkVariable * pNetwork =
			dynamic_cast<NetworkVariable *>(rVariables[i]);
		BehaviorVariable * pBehavior =
			dynamic_cast<BehaviorVariable *>(rVariables[i]);
		if (pNetwork)
		{
			const Network * pNet = pNetwork->pNetwork();
			v.kind = SimulatedValues::EDGES;
			v.ints.reserve(3 * pNet->tieCount());
			for (TieIterator iter = pNet->ties(); iter.valid(); iter.next())
			{
				v.ints.push_back(iter.ego() + 1);
				v.ints.push_back(iter.alter() + 1);
				v.ints.push_back(iter.value());
			}
		}
		else if (pBehavior)
		{
			v.kind = SimulatedValues::INTEGERS;
			v.ints.assign(pBehavior->values(),
				pBehavior->values() + pBehavior->n());
		}
		else
		{
			throw std::domain_error(rVariables[i]->name() +
				": unexpected class of DependentVariable");
		}
	}
	for (unsigned i = 0; i < rContinuous.size(); i++)
	{
		SimulatedValues & v = (*pValues)[rVariables.size() + i];
		v.kind = SimulatedValues::REALS;
		v.reals.assign(rContinuous[i]->values(),
			rContinuous[i]->values() + rContinuous[i]->n());
	}
}

// The R object for one variable, as var_to_sexp or getContinuousValues
// would make it.
SEXP simulatedValuesToSexp(const SimulatedValues & v)
{
	SEXP ans;
	if (v.kind == SimulatedValues::EDGES)
	{
		int nties = v.ints.size() / 3;
		ans = PROTECT(Rf_allocMatrix(INTSXP, nties, 3));
		int * ians = INTEGER(ans);
		for (int t = 0; t < nties; t++)
		{
			ians[t] = v.ints[3 * t];
			ians[nties + t] = v.ints[3 * t + 1];
			ians[2 * nties + t] = v.ints[3 * t + 2];
		}
	}
	else if (v.kind == SimulatedValues::INTEGERS)
	{
		ans = PROTECT(Rf_allocVector(INTSXP, v.ints.size()));
		std::copy(v.ints.begin(), v.ints.end(), INTEGER(ans));
	}
	else
	{
		ans = PROTECT(Rf_allocVector(REALSXP, v.reals.size()));
		std::copy(v.reals.begin(), v.reals.end(), REAL(ans));
	}
	UNPROTECT(1);
	return ans;
}

// ----------------------------------------------------------------------------
// Shared by the serial and the threaded entry points
// ----------------------------------------------------------------------------

// Runs one period of a forward simulation and computes its statistics and
// scores (forwardModel, forwardModelThreaded).
void simulatePeriod(EpochSimulation * pSimulation, Data * pData,
	Model * pModel, const vector<StatisticSpec> & rSpecs, int group,
	int period, vector<double> * pStatistic, vector<double> * pScore)
{
	pSimulation->runEpoch(period);
	State state(pSimulation);
	StatisticCalculator calculator(pData, pModel, &state, period);
	computeStatistics(rSpecs, &calculator, period, group, pData, pSimulation,
		pStatistic, pScore);
}

// Settings of an ML simulation for one period, and its starting chain (a
// copy of pStart) (mlPeriod, mlChainsThreaded).
void setUpMLSimulation(MLSimulation * pSimulation, const Model * pModel,
	int groupPeriod, double permutationLength, Chain * pStart)
{
	pSimulation->simpleRates(pModel->simpleRates());
	pSimulation->currentPermutationLength(permutationLength);
	pSimulation->missingNetworkProbability(
		pModel->missingNetworkProbability(groupPeriod));
	pSimulation->missingBehaviorProbability(
		pModel->missingBehaviorProbability(groupPeriod));
	pSimulation->pChain(pStart->copyChain());
}

// nrunMH Metropolis-Hastings steps without scores and derivatives, then the
// probabilities of the resulting chain with the scores and derivatives asked
// for (mlPeriod, mlChainsThreaded).
// Without scores and derivatives (bayesChainSteps) the probabilities are not
// computed again: the MH steps leave the stored probabilities of the chain
// at the current parameters, and every later use of the stored chain
// (bayesLoglik, the next bayesChainSteps) starts with runEpoch, which
// computes them all again. Only the end state is needed, for
// createEndStateDifferences (finishMLChain).
void runMLSteps(MLSimulation * pSimulation, int period, int nrunMH,
	bool scores, bool derivatives)
{
	pSimulation->overrideModelFlags(false, false);
	pSimulation->numberMLSteps(nrunMH);
	pSimulation->runEpoch(period);
	pSimulation->overrideModelFlags(scores, derivatives);
	if (scores || derivatives)
	{
		pSimulation->updateProbabilities(pSimulation->pChain(),
			pSimulation->pChain()->pFirst()->pNext(),
			pSimulation->pChain()->pLast()->pPrevious());
	}
	else
	{
		pSimulation->gotoLastState();
	}
}

// Prepares the chain of an ML simulation for storing (mlPeriod,
// mlChainsThreaded).
void finishMLChain(MLSimulation * pSimulation)
{
	pSimulation->pChain()->createInitialStateDifferences();
	pSimulation->createEndStateDifferences();
}

// Acceptances and rejections (variables x NBRTYPES, column-major as the R
// matrices) and aborts (NBRTYPES) of the MH steps of an ML simulation.
void copyMLCounts(const MLSimulation * pSimulation, int * pAccepts,
	int * pRejects, int * pAborts)
{
	const vector<DependentVariable *> & rVariables =
		pSimulation->rVariables();
	int numberVariables = rVariables.size();
	for (int i = 0; i < NBRTYPES; i++)
	{
		pAborts[i] = pSimulation->aborts(i);
		for (int j = 0; j < numberVariables; j++)
		{
			pAccepts[i + NBRTYPES * j] = rVariables[j]->acceptances(i);
			pRejects[i + NBRTYPES * j] = rVariables[j]->rejections(i);
		}
	}
}

// The number of parameters in the effects list.
int parameterCount(SEXP EFFECTSLIST)
{
	int dim = 0;
	for (int i = 0; i < Rf_length(EFFECTSLIST); i++)
	{
		dim += Rf_length(VECTOR_ELT(VECTOR_ELT(EFFECTSLIST, i), 0));
	}
	return dim;
}

// The (unprotected) list sims[[group]][[variable]][[period]] of empty
// lists for the simulated dependent variables.
SEXP allocateSims(const vector<Data *> & rGroupData)
{
	int nGroups = rGroupData.size();
	int nVariables = rGroupData[0]->rDependentVariableData().size();
	SEXP sims = PROTECT(Rf_allocVector(VECSXP, nGroups));
	for (int group = 0; group < nGroups; group++)
	{
		SEXP groupSims = Rf_allocVector(VECSXP, nVariables);
		SET_VECTOR_ELT(sims, group, groupSims);
		int periods = rGroupData[group]->observationCount() - 1;
		for (int variable = 0; variable < nVariables; variable++)
		{
			SET_VECTOR_ELT(groupSims, variable,
				Rf_allocVector(VECSXP, periods));
		}
	}
	UNPROTECT(1);
	return sims;
}

// A 64-bit seed for a task's random stream, from R's generator (call
// between GetRNGstate and PutRNGstate, on R's thread).
std::uint64_t drawTaskSeed()
{
	std::uint64_t hi = (std::uint64_t) (unif_rand() * 4294967296.0);
	std::uint64_t lo = (std::uint64_t) (unif_rand() * 4294967296.0);
	return (hi << 32) ^ lo;
}

// Runs worker() on nThreads threads (this one included; fewer if no more can
// be started). An exception in a worker stops the others at their next task
// (they test failed()); the first message is thrown by rethrowFirst().
class WorkerPool
{
public:
	void run(int nThreads, const std::function<void()> & worker)
	{
		auto guarded = [&]()
		{
			try
			{
				worker();
			}
			catch (const std::exception & e)
			{
				this->record(e.what());
			}
			catch (...)
			{
				this->record("unknown error in a simulation thread");
			}
		};
		vector<std::thread> pool;
		try
		{
			for (int i = 1; i < nThreads; i++)
			{
				pool.emplace_back(guarded);
			}
		}
		catch (...)
		{
			// fewer threads could be started: the others share the work
		}
		guarded();
		for (unsigned i = 0; i < pool.size(); i++)
		{
			pool[i].join();
		}
	}

	// Runs body(k) for k = 0, ..., nTasks - 1 on at most nThreads threads,
	// each task once. Every thread first calls makeBody() for its own body,
	// which holds the thread's state (simulation objects, random stream).
	// After a failure no new task is started.
	template <class MakeBody>
	void runTasks(int nThreads, size_t nTasks, MakeBody makeBody)
	{
		std::atomic<size_t> nextTask(0);
		if ((size_t) nThreads > nTasks)
		{
			nThreads = nTasks;
		}
		this->run(nThreads, [&]()
		{
			auto body = makeBody();
			for (;;)
			{
				if (this->failed())
				{
					break;
				}
				size_t k = nextTask++;
				if (k >= nTasks)
				{
					break;
				}
				body(k);
			}
		});
	}

	bool failed() const
	{
		return this->lfailed.load();
	}

	void rethrowFirst() const
	{
		if (this->failed())
		{
			throw std::runtime_error(this->lfirstError);
		}
	}

private:
	void record(const char * message)
	{
		std::lock_guard<std::mutex> lock(this->lmutex);
		if (!this->lfailed.exchange(true))
		{
			this->lfirstError = message;
		}
	}

	std::atomic<bool> lfailed {false};
	std::mutex lmutex;
	string lfirstError;
};
}

// Bayesian estimation (multi_siena): see bayesChainSteps, bayesLoglik.
namespace
{
// One row of CALLGRID with its ML simulation.
struct BayesRow
{
	int group;
	int period;
	int groupPeriod;
	// the member of the population (adaptive direction sampling, 0-based)
	// given in the third column of CALLGRID; -1 if CALLGRID has two columns
	int member;
	std::unique_ptr<MLSimulation> pSim;
};

// The number of members of the population: MEMBER = c(member, nMembers).
int bayesMemberCount(SEXP MEMBER)
{
	return Rf_length(MEMBER) >= 2 ? INTEGER(MEMBER)[1] : 1;
}

// Builds the ML simulations of the rows of CALLGRID (group, period; 1-based),
// each just after the parameters of its group (row of THETAMAT, groups by
// parameters, NA for the rates of the other groups) are set: the effects take
// their parameters when they are created, so later updates do not change
// them, and the simulation keeps the basic rates of its group
// (overrideBasicRate), which are otherwise read from the model when a
// simulation starts its period. So the rows can run in any order, or at the
// same time, each with its own parameters. Afterwards every group's own basic
// rates are set on the model (the first non-NA value of every column), as
// before. setUp(pSim, row) gives a simulation its settings and starting chain.
// If CALLGRID has a third column (member, 1-based; adaptive direction
// sampling), THETAMAT has the rows of all nMembers = MEMBER[2] members, member
// by member, and the parameters of a row are in THETAMAT[(member - 1) *
// nGroups + group, ].
template <class SetUp>
void buildBayesRows(SEXP DATAPTR, SEXP MODELPTR, SEXP EFFECTSLIST,
	SEXP THETAMAT, SEXP CALLGRID, SEXP MEMBER, vector<BayesRow> * pRows,
	SetUp setUp)
{
	vector<Data *> * pGroupData = (vector<Data *> *) R_ExternalPtrAddr(DATAPTR);
	Model * pModel = (Model *) R_ExternalPtrAddr(MODELPTR);
	int nThetaRows = Rf_nrows(THETAMAT);
	int nPar = Rf_ncols(THETAMAT);
	const double * thetaMat = REAL(THETAMAT);
	int nRows = Rf_nrows(CALLGRID);
	const int * callGrid = INTEGER(CALLGRID);
	bool memberColumn = Rf_ncols(CALLGRID) >= 3;
	int nMembers = memberColumn ? bayesMemberCount(MEMBER) : 1;
	if (nMembers < 1 || nThetaRows % nMembers != 0)
	{
		throw std::invalid_argument("thetaMat does not match the members");
	}
	int nGroups = nThetaRows / nMembers;
	if (nPar != parameterCount(EFFECTSLIST))
	{
		throw std::invalid_argument("thetaMat does not match the effects");
	}
	SEXP theta = PROTECT(Rf_allocVector(REALSXP, nPar));
	pRows->resize(nRows);
	for (int r = 0; r < nRows; r++)
	{
		BayesRow & row = (*pRows)[r];
		row.group = callGrid[r] - 1;
		row.period = callGrid[nRows + r] - 1;
		if (row.group < 0 || row.group >= nGroups ||
			row.group >= (int) pGroupData->size())
		{
			UNPROTECT(1);
			throw std::invalid_argument("callGrid: invalid group");
		}
		row.member = memberColumn ? callGrid[2 * (size_t) nRows + r] - 1 : -1;
		if (memberColumn && (row.member < 0 || row.member >= nMembers))
		{
			UNPROTECT(1);
			throw std::invalid_argument("callGrid: invalid member");
		}
		row.groupPeriod = periodFromStart(*pGroupData, row.group, row.period);
		int thetaRow = row.group + (memberColumn ? row.member * nGroups : 0);
		for (int j = 0; j < nPar; j++)
		{
			REAL(theta)[j] = thetaMat[thetaRow + (size_t) nThetaRows * j];
		}
		updateParameters(EFFECTSLIST, theta, pGroupData, pModel);
		row.pSim.reset(new MLSimulation((*pGroupData)[row.group], pModel));
		for (LongitudinalData * pVariableData :
			(*pGroupData)[row.group]->rDependentVariableData())
		{
			row.pSim->overrideBasicRate(pVariableData, row.period,
				pModel->basicRateParameter(pVariableData, row.period));
		}
		setUp(row.pSim.get(), row);
	}
	for (int j = 0; j < nPar; j++)
	{
		double value = NA_REAL;
		for (int g = 0; g < nGroups; g++)
		{
			double x = thetaMat[g + (size_t) nThetaRows * j];
			if (!ISNAN(x))
			{
				value = x;
				break;
			}
		}
		REAL(theta)[j] = value;
	}
	updateParameters(EFFECTSLIST, theta, pGroupData, pModel);
	UNPROTECT(1);
}

// The stored chain of a group period that belongs to chain set MEMBER =
// c(member, nMembers) (member 0-based; adaptive direction sampling in
// multi_siena keeps nMembers chains per group period, the last nMembers of
// the store): element size - nMembers + member. MEMBER = c(0, 1) is the last
// stored chain, the one used without adaptive direction sampling.
// A row with a member column (see buildBayesRows) uses that member instead.
size_t bayesChainIndex(const vector<Chain *> & rStore, SEXP MEMBER,
	const BayesRow & row)
{
	int member = 0;
	int nMembers = 1;
	if (Rf_length(MEMBER) >= 2)
	{
		member = INTEGER(MEMBER)[0];
		nMembers = INTEGER(MEMBER)[1];
	}
	if (row.member >= 0)
	{
		member = row.member;
	}
	if (nMembers < 1 || member < 0 || member >= nMembers ||
		(int) rStore.size() < nMembers)
	{
		throw std::logic_error("bayes chains: no stored chain for this member");
	}
	return rStore.size() - nMembers + member;
}

// Replaces the stored chain number INDEX of the group period by a copy of
// the chain (for the last one as deleteLastChainStore and chainStore).
void bayesReplaceChain(Model * pModel, int groupPeriod, size_t index,
	const Chain & rChain)
{
	vector<Chain *> & rStore = pModel->rChainStore(groupPeriod);
	Chain * pCopy = rChain.copyChain();
	delete rStore[index];
	rStore[index] = pCopy;
}
}

extern "C"
{

/**
 *  Does one forward simulation for all the data by period within group
 */
SEXP forwardModel(SEXP DERIV, SEXP DATAPTR, SEXP SEEDS,
	SEXP FROMFINITEDIFF, SEXP MODELPTR, SEXP EFFECTSLIST,
	SEXP THETA, SEXP RANDOMSEED2, SEXP RETURNDEPS, SEXP NEEDSEEDS,
	SEXP USESTREAMS, SEXP ADDCHAINTOSTORE, SEXP RETURNCHAINS, SEXP RETURNLOGLIK,
	SEXP RETURNACTORSTATISTICS, SEXP RETURNCHANGECONTRIBUTIONS, SEXP RETURNDATAFRAME)
{
	SEXP NEWRANDOMSEED = PROTECT(Rf_duplicate(RANDOMSEED2)); // for parallel testing only

	/* create a simulation and return the observed statistics and scores */

	/* get hold of the data vector */
	vector<Data *> * pGroupData = (vector<Data *> *) R_ExternalPtrAddr(DATAPTR);

	/* get hold of the model object */
	Model * pModel = (Model *) R_ExternalPtrAddr(MODELPTR);
	//	Rprintf("%x %x\n", pGroupData, pModel);
	int nGroups = pGroupData->size();

	/* find total number of periods to process */
	int totObservations = totalPeriods(*pGroupData);
	int fromFiniteDiff = Rf_asInteger(FROMFINITEDIFF);
	int useStreams = Rf_asInteger(USESTREAMS);
	int addChainToStore = sexp_to_int(ADDCHAINTOSTORE, 0);
	int returnDependents = Rf_asInteger(RETURNDEPS);
	int returnChains = sexp_to_int(RETURNCHAINS, 0);
	int returnLoglik = sexp_to_int(RETURNLOGLIK, 0);
	int returnActorStatistics = sexp_to_int(RETURNACTORSTATISTICS, 0);
	int returnChangeContributions = sexp_to_int(RETURNCHANGECONTRIBUTIONS, 0);
	int returnDataFrame = sexp_to_int(RETURNDATAFRAME, 0);
	int deriv = Rf_asInteger(DERIV);
	int needSeeds = Rf_asInteger(NEEDSEEDS);

	/* set the deriv flag on the model */
	pModel->needScores(deriv);
	pModel->needDerivatives(false);
//	pModel->needDerivatives(deriv); // ABC

	/* set the chain flag on the model */
	pModel->needChain(returnChains == 1 || addChainToStore == 1
			|| returnLoglik == 1 || returnChangeContributions == 1);

	/* set the change contribution flag on the model */
	pModel->needChangeContributions(returnChangeContributions);

	/* update the parameters */
	updateParameters(EFFECTSLIST, THETA, pGroupData, pModel);

	/* ans will be the return value */
	SEXP ans = PROTECT(Rf_allocVector(VECSXP, 10));

	/* count up the total number of parameters */
	int dim = parameterCount(EFFECTSLIST);

	/* the effects list as plain C++, read once for all periods */
	vector<StatisticSpec> statisticSpecs;
	parseStatisticSpecs(EFFECTSLIST, &statisticSpecs);

	/* get the random seed from R into memory */
	GetRNGstate();

	/* fra will contain the simulated statistics and must be initialised
	   to 0. Use rfra to reduce function evaluations. */
	SEXP fra;
	double * rfra;
	PROTECT(fra = Rf_allocMatrix(REALSXP, dim, totObservations));
	rfra = REAL(fra);
	for (int i = 0; i < Rf_length(fra); i++)
	{
		rfra[i] = 0;
	}
	/* ntim is the total time taken in each period (relevant for conditional
		 estimation) */
	SEXP ntim;
	double * rntim;
	PROTECT(ntim = Rf_allocVector(REALSXP, totObservations));
	rntim = REAL(ntim);
	for (int i = 0; i < Rf_length(ntim); i++)
		rntim[i] = 0.0;

	/* sims will be the returned simulated dependent variables */
	SEXP sims = PROTECT(returnDependents ? allocateSims(*pGroupData) :
		Rf_allocVector(VECSXP, nGroups));
	/* chains will be the returned chains */
	SEXP chains = PROTECT(Rf_allocVector(VECSXP, nGroups));
	if (returnChains)
	{
		for (int group = 0; group < nGroups; group++)
		{
			SET_VECTOR_ELT(chains, group,
				Rf_allocVector(VECSXP, (*pGroupData)[group]->
					observationCount() - 1));
		}
	}

	/* changeContributionChain will be the returned change contributions for all chains */
	SEXP changeContributionChains = PROTECT(Rf_allocVector(VECSXP, nGroups));
	if (returnChangeContributions)
	{
		for (int group = 0; group < nGroups; group++)
		{
			SET_VECTOR_ELT(changeContributionChains, group,
					Rf_allocVector(VECSXP, (*pGroupData)[group]->observationCount() - 1));
		}
	}

	/* actorStats will be the returned statistics of individual actors*/
	SEXP actorStats = PROTECT(Rf_allocVector(VECSXP,nGroups));
	if(returnActorStatistics)
	{
		SEXP NETWORKTYPES;
		NETWORKTYPES = createRObjectAttributes(EFFECTSLIST, actorStats);
		int objEffects = Rf_length(NETWORKTYPES);
		for (int group = 0; group < nGroups; group++)
		{
			SET_VECTOR_ELT(actorStats, group, Rf_allocVector(VECSXP, (*pGroupData)[group]->observationCount()-1));
			for (int p = 0; p < (*pGroupData)[group]->observationCount()-1; p++)
			{
				SET_VECTOR_ELT(VECTOR_ELT(actorStats,group), p, Rf_allocVector(VECSXP,objEffects));
			}
		}
	}

	/* loglik will be the returned log likelihoods */
	SEXP logliks = PROTECT(Rf_allocVector(REALSXP, totObservations));
	double * Rlogliks = REAL(logliks);

	/* seed store is a list to save the random states */
	SEXP seedstore = PROTECT(Rf_allocVector(VECSXP, nGroups));
	for (int group = 0; group < nGroups; group++)
	{
		SET_VECTOR_ELT(seedstore, group,
			Rf_allocVector(VECSXP, (*pGroupData)[group]->observationCount() - 1));
	}

	/* rs will allow us to access or set the .Random.seed in R */
	SEXP rs = PROTECT(Rf_install(".Random.seed"));

	/* scores will hold the return values of the scores */
	SEXP scores;
	double *rscores;
	PROTECT(scores = Rf_allocMatrix(REALSXP, dim, totObservations));
	rscores = REAL(scores);
	for (int i = 0; i < Rf_length(scores); i++)
		rscores[i] = 0.0;

	int periodFromStart = 0;

	SEXP Cgstr = R_NilValue;
	SEXP STREAMS = R_NilValue;
	SEXP ans2, ans3, ans4, R_fcall1, R_fcall2, R_fcall3, R_fcall4;
	SEXP seedvector;

	if (useStreams)
	{
		// create an R character string
		PROTECT(Cgstr = Rf_allocVector(STRSXP,1));
		SET_STRING_ELT(Cgstr, 0, Rf_mkChar("Cg"));

		// find out which stream we are using
		PROTECT(R_fcall1 = Rf_lang1(Rf_install(".lec.GetStreams")));
		PROTECT(STREAMS = Rf_eval(R_fcall1, R_GlobalEnv));
	}

	/* group loop here */
	for (int group = 0; group < nGroups; group++)
	{
		/* random states need store (not fromFiniteDiff)
		   or restore (fromFiniteDiff) for each period
		   within each  group */
		SEXP seeds = R_NilValue;
		if (fromFiniteDiff)
		{
			seeds = VECTOR_ELT(SEEDS, group);
		}

		/* find out how many periods in this Data object */
		Data * pData = (*pGroupData)[group];
		int observations = pData->observationCount();

		/* create my epochsimulation object (freed also on exceptions) */
		std::unique_ptr<EpochSimulation> pEpochSimulation(
			new EpochSimulation(pData, pModel));

		for (int period = 0; period < observations - 1; period++)
		{

			periodFromStart++;

			if (!Rf_isNull(RANDOMSEED2)) /* parallel testing versus Siena3 */
			{
				// overwrite R's random number seed
				Rf_defineVar(rs, RANDOMSEED2, R_GlobalEnv);
				// get it into memory
				GetRNGstate();
				// move on one
				nextDouble();
				// write it back to R
				PutRNGstate();
			}
			else /* normal run */
			{
				if (fromFiniteDiff) /* restore state */
				{
					if (useStreams) /* using lecuyer random numbers */
					{
						// overwrite the current state in R
						PROTECT(R_fcall2 = Rf_lang4(Rf_install("[[<-"),
								Rf_install(".lec.Random.seed.table"), Cgstr,
								VECTOR_ELT(seeds, period)));
						PROTECT(ans2 = Rf_eval(R_fcall2, R_GlobalEnv));
						// get the overwritten state into C table
						PROTECT(R_fcall3 =
							Rf_lang2(Rf_install(".lec.CurrentStream"),
								STREAMS));
						PROTECT(ans3 = Rf_eval(R_fcall3, R_GlobalEnv));
						UNPROTECT(4);
					}
					else /* using normal random numbers */
					{
						// overwrite R's current state
						Rf_defineVar(rs, VECTOR_ELT(seeds, period),
							R_GlobalEnv);
						// get the value from .Random.seed into memory
						GetRNGstate();
					}
				}
				else /* save state */
				{
					if (needSeeds)
					{
						if (useStreams)
						{
							PROTECT(R_fcall2 =
								Rf_lang2(Rf_install(".lec.ResetNextSubstream"),
									STREAMS));
							PROTECT(ans2 = Rf_eval(R_fcall2, R_GlobalEnv));

							PROTECT(R_fcall3 =
								Rf_lang2(Rf_install(".lec.CurrentStream"),
									STREAMS));
							PROTECT(ans3 = Rf_eval(R_fcall3, R_GlobalEnv));
							// get the relevant current state from R
							PROTECT(R_fcall4 = Rf_lang3(Rf_install("[["),
									Rf_install(".lec.Random.seed.table"),
									Cgstr));
							ans4 = Rf_eval(R_fcall4, R_GlobalEnv);
							// value is not kept unless we duplicate it
							PROTECT(seedvector = Rf_duplicate(ans4));
							// store the Cg values
							SET_VECTOR_ELT(VECTOR_ELT(seedstore, group),
								period, seedvector);
							UNPROTECT(6);
						}
						else
						{
							PutRNGstate();
							SET_VECTOR_ELT(VECTOR_ELT(seedstore, group),
								period, R_getVar(rs, R_GlobalEnv, TRUE));
						}
					}
				}
			}

			/* only needed for forward chains */
			if (pModel->needChain())
			{
				pEpochSimulation->clearChain();
			}
			/* run the epoch simulation for this period */
			vector<double> statistic(dim);
			vector<double> score(dim);
			simulatePeriod(pEpochSimulation.get(), pData, pModel,
				statisticSpecs, group, period, &statistic, &score);
			/* fill up matrices for  return value list */
			int iii = (periodFromStart - 1) * dim;
			for (unsigned effectNo = 0; effectNo < statistic.size();
				 effectNo++)
			{
				rfra[iii + effectNo] = statistic[effectNo];
				rscores[iii + effectNo] = score[effectNo];
			}

			if(returnActorStatistics)
			{
				State State(pEpochSimulation.get());
				StatisticCalculator Calculator(pData, pModel, &State, period, returnActorStatistics);
				vector<double *> actorStatistics;
				getActorStatistics(EFFECTSLIST, &Calculator, &actorStatistics);
				int actors = pData->rDependentVariableData()[0]->n();
				for(unsigned e = 0; e < actorStatistics.size(); e++)
				{
					SEXP actorStatsValues;
					PROTECT(actorStatsValues = Rf_allocVector(REALSXP, actors));
					double * astats = REAL(actorStatsValues);
					for(int i = 0; i < actors; i++)
					{
						astats[i] = actorStatistics.at(e)[i];
					}
					SET_VECTOR_ELT(VECTOR_ELT(VECTOR_ELT(actorStats,group), period), e, actorStatsValues);
					UNPROTECT(1);
				}
			}
			if (pModel->conditional())
			{
				rntim[periodFromStart - 1] = pEpochSimulation->time();
			}
			// get simulated network
			if (returnDependents)
			{
				const vector<DependentVariable *> rVariables =
					pEpochSimulation->rVariables();
				for (unsigned i = 0; i < rVariables.size(); i++)
				{
					// Rprintf("attach var %d (2)\n", i);
					SET_VECTOR_ELT(VECTOR_ELT(VECTOR_ELT(sims, group), i), period,
							var_to_sexp(rVariables[i]));
				}
                
                const vector<ContinuousVariable *> rContinuousVariables =
                    pEpochSimulation->rContinuousVariables();
                for (unsigned i = 0; i < rContinuousVariables.size(); i++)
                {
                    ContinuousVariable * pContinuousVariable =
                        rContinuousVariables[i];
                    SEXP theseValues = getContinuousValues(*pContinuousVariable);
                        SET_VECTOR_ELT(VECTOR_ELT(VECTOR_ELT(sims,
                                    group), i + rVariables.size()),
                                    period, theseValues);
                }
			}
			if (returnChains)
			{
				SEXP thisChain;
				if (returnDataFrame)
				{
					thisChain = getChainDFPlus(*(pEpochSimulation->pChain()), false);
				}
				else
				{
					thisChain = getChainList(*(pEpochSimulation->pChain()));
				}
				SET_VECTOR_ELT(VECTOR_ELT(chains, group), period, thisChain);
			}
			if(returnChangeContributions)
			{
				SEXP thisChangeContributions = getChangeContributionsList(*(pEpochSimulation->pChain()), EFFECTSLIST);
				SET_VECTOR_ELT(VECTOR_ELT(changeContributionChains, group), period, thisChangeContributions);
			}
			if (returnLoglik)
			{
				pEpochSimulation->simpleRates(pModel->simpleRates());
				Rlogliks[periodFromStart - 1] =
					pEpochSimulation->calculateLikelihood();
			}
			if (addChainToStore)
			{
				pModel->chainStore(*(pEpochSimulation->pChain()),
					periodFromStart - 1);
			}
		} /* end of period */
	} /* end of group */

	/* send the .Random.seed back to R */
	PutRNGstate();
	NEWRANDOMSEED = R_getVar(rs, R_GlobalEnv, TRUE);

	/* set up the return object */
	if (!fromFiniteDiff)
	{
		if (needSeeds)
		{
			SET_VECTOR_ELT(ans, 2, seedstore);
		}
	}
	if (deriv)
	{
		SET_VECTOR_ELT(ans, 1, scores);
	}
	if (returnDependents)
	{
		SET_VECTOR_ELT(ans, 5, sims);/* not done in phase 2 !!test this */
	}
	SET_VECTOR_ELT(ans, 0, fra);
	SET_VECTOR_ELT(ans, 3, ntim);

	if (!Rf_isNull(RANDOMSEED2))
	{
		SET_VECTOR_ELT(ans, 4, NEWRANDOMSEED);
	}
	if (useStreams)
	{
		UNPROTECT(3);
	}
	SET_VECTOR_ELT(ans, 6, chains);
	SET_VECTOR_ELT(ans, 7, logliks);
	SET_VECTOR_ELT(ans, 8, changeContributionChains);
	SET_VECTOR_ELT(ans, 9, actorStats);
	UNPROTECT(12);
	return(ans);
}

/**
 * Runs NSIMS independent forward simulations of all periods of all groups,
 * spread over THREADS threads (the calling thread included).
 *
 * This is forwardModel for nbrNodes run as threads, with the same options
 * except the parallel testing seed (RANDOMSEED2) and L'Ecuyer streams. The
 * worker threads use no R objects: they keep their results in C++ (simulated
 * variables as plain vectors, the chains taken over from the simulations,
 * actor statistics as vectors) and the R objects are made on this thread
 * afterwards, as forwardModel makes them. The chains are stored on the model
 * (ADDCHAINTOSTORE) in the order of forwardModel called NSIMS times.
 *
 * Every (simulation, group, period) is one task with its own random stream
 * (ThreadRandomStream), seeded by a 64-bit number drawn from R's generator
 * before any thread starts, or taken from SEEDS. So the results depend on the
 * R seed (or SEEDS) only, not on the number of threads or on which thread
 * runs which task; they differ from those of forwardModel (other random
 * numbers), within Monte Carlo error.
 *
 * SEEDS: NULL, or a list of NSIMS seed vectors as returned with RETURNSEEDS;
 * simulation i then uses the random numbers of the simulation that returned
 * SEEDS[[i]] (finite differences: the same simulations with other
 * parameters). No random numbers are drawn from R's generator then.
 *
 * Returns a list of NSIMS elements, each list(fra, scores, ntim, sims, seeds,
 * chains, logliks, changeContributions, actorStats): fra and scores (NULL if
 * !DERIV) dim x totalPeriods matrices and ntim as in forwardModel; sims,
 * chains, logliks, changeContributions and actorStats (NULL if not asked for)
 * as elements 6, 7, 8, 9 and 10 of its result; seeds (NULL if !RETURNSEEDS) a
 * numeric vector with the high and low 32 bits of the seed of every period.
 */
SEXP forwardModelThreaded(SEXP NSIMS, SEXP THREADS, SEXP DERIV,
	SEXP DATAPTR, SEXP MODELPTR, SEXP EFFECTSLIST, SEXP THETA,
	SEXP RETURNDEPS, SEXP SEEDS, SEXP RETURNSEEDS, SEXP RETURNCHAINS,
	SEXP RETURNDATAFRAME, SEXP RETURNLOGLIK, SEXP RETURNACTORSTATISTICS,
	SEXP RETURNCHANGECONTRIBUTIONS, SEXP ADDCHAINTOSTORE)
{
	vector<Data *> * pGroupData = (vector<Data *> *) R_ExternalPtrAddr(DATAPTR);
	Model * pModel = (Model *) R_ExternalPtrAddr(MODELPTR);
	int nGroups = pGroupData->size();
	int totObservations = totalPeriods(*pGroupData);
	int nsims = Rf_asInteger(NSIMS);
	int nThreads = Rf_asInteger(THREADS);
	int deriv = Rf_asInteger(DERIV);
	bool returnDeps = Rf_asLogical(RETURNDEPS) == TRUE;
	bool returnSeeds = sexp_to_int(RETURNSEEDS, 0) == 1;
	bool returnChains = sexp_to_int(RETURNCHAINS, 0) == 1;
	bool returnDataFrame = sexp_to_int(RETURNDATAFRAME, 0) == 1;
	bool returnLoglik = sexp_to_int(RETURNLOGLIK, 0) == 1;
	bool returnActorStatistics = sexp_to_int(RETURNACTORSTATISTICS, 0) == 1;
	bool returnChangeContributions =
		sexp_to_int(RETURNCHANGECONTRIBUTIONS, 0) == 1;
	bool addChainToStore = sexp_to_int(ADDCHAINTOSTORE, 0) == 1;
	bool givenSeeds = !Rf_isNull(SEEDS);
	if (nsims < 1 || nsims == NA_INTEGER)
	{
		throw std::invalid_argument("forwardModelThreaded: nsims < 1");
	}
	if (nThreads < 1 || nThreads == NA_INTEGER)
	{
		nThreads = 1;
	}
	if (givenSeeds)
	{
		if (TYPEOF(SEEDS) != VECSXP || Rf_length(SEEDS) != nsims)
		{
			throw std::invalid_argument(
				"forwardModelThreaded: seeds do not match nsims");
		}
		for (int sim = 0; sim < nsims; sim++)
		{
			SEXP s = VECTOR_ELT(SEEDS, sim);
			if (TYPEOF(s) != REALSXP || Rf_length(s) != 2 * totObservations)
			{
				throw std::invalid_argument(
					"forwardModelThreaded: seeds do not match the periods");
			}
		}
	}

	/* model flags as in forwardModel */
	bool needChain = returnChains || addChainToStore || returnLoglik ||
		returnChangeContributions;
	bool keepChain = returnChains || returnChangeContributions ||
		addChainToStore;
	pModel->needScores(deriv);
	pModel->needDerivatives(false);
	pModel->needChain(needChain);
	pModel->needChangeContributions(returnChangeContributions);
	updateParameters(EFFECTSLIST, THETA, pGroupData, pModel);
	bool conditional = pModel->conditional();

	vector<StatisticSpec> specs;
	parseStatisticSpecs(EFFECTSLIST, &specs);
	int dim = specs.size();
	vector<EffectInfo *> actorEffects;
	if (returnActorStatistics)
	{
		parseActorStatisticEffects(EFFECTSLIST, &actorEffects);
	}

	/* the tasks, with seeds from R's generator (on this thread) or SEEDS */
	struct Task
	{
		int sim;
		int group;
		int period;
		int column;
		std::uint64_t seed;
	};
	vector<Task> tasks;
	GetRNGstate();
	for (int sim = 0; sim < nsims; sim++)
	{
		const double * given = givenSeeds ? REAL(VECTOR_ELT(SEEDS, sim)) : 0;
		int column = 0;
		for (int group = 0; group < nGroups; group++)
		{
			int observations = (*pGroupData)[group]->observationCount();
			for (int period = 0; period < observations - 1; period++)
			{
				std::uint64_t seed = given ?
					((std::uint64_t) given[2 * column] << 32) ^
						(std::uint64_t) given[2 * column + 1] :
					drawTaskSeed();
				Task task = {sim, group, period, column++, seed};
				tasks.push_back(task);
			}
		}
	}
	PutRNGstate();

	/* the return value; workers write into the (disjoint) columns */
	SEXP ans = PROTECT(Rf_allocVector(VECSXP, nsims));
	vector<double *> rfra(nsims);
	vector<double *> rscores(nsims, (double *) 0);
	vector<double *> rntim(nsims);
	vector<double *> rlogliks(nsims, (double *) 0);
	for (int sim = 0; sim < nsims; sim++)
	{
		SEXP one = Rf_allocVector(VECSXP, 9);
		SET_VECTOR_ELT(ans, sim, one);
		SEXP fra = Rf_allocMatrix(REALSXP, dim, totObservations);
		SET_VECTOR_ELT(one, 0, fra);
		rfra[sim] = REAL(fra);
		std::fill(rfra[sim], rfra[sim] + (size_t) dim * totObservations, 0.0);
		if (deriv)
		{
			SEXP scores = Rf_allocMatrix(REALSXP, dim, totObservations);
			SET_VECTOR_ELT(one, 1, scores);
			rscores[sim] = REAL(scores);
			std::fill(rscores[sim],
				rscores[sim] + (size_t) dim * totObservations, 0.0);
		}
		SEXP ntim = Rf_allocVector(REALSXP, totObservations);
		SET_VECTOR_ELT(one, 2, ntim);
		rntim[sim] = REAL(ntim);
		std::fill(rntim[sim], rntim[sim] + totObservations, 0.0);
		if (returnLoglik)
		{
			SEXP logliks = Rf_allocVector(REALSXP, totObservations);
			SET_VECTOR_ELT(one, 6, logliks);
			rlogliks[sim] = REAL(logliks);
			std::fill(rlogliks[sim], rlogliks[sim] + totObservations, 0.0);
		}
	}

	/* what a task leaves for this thread */
	struct TaskOutput
	{
		vector<SimulatedValues> values;
		std::unique_ptr<Chain> pChain;
		vector<vector<double> > actorStatistics;
	};
	vector<TaskOutput> outputs(tasks.size());

	WorkerPool workers;
	workers.runTasks(nThreads, tasks.size(), [&]()
	{
		// Per thread: one simulation object per group, reused for all tasks
		// of this thread (as forwardModel reuses it for the periods of a
		// group), and the random stream.
		return [&,
			simulations = vector<std::unique_ptr<EpochSimulation> >(nGroups),
			stream = std::unique_ptr<ThreadRandomStream>(
				new ThreadRandomStream(0)),
			statistic = vector<double>(dim),
			score = vector<double>(dim)](size_t k) mutable
		{
			const Task & task = tasks[k];
			TaskOutput & out = outputs[k];
			Data * pData = (*pGroupData)[task.group];
			std::unique_ptr<EpochSimulation> & pSim = simulations[task.group];
			if (!pSim)
			{
				pSim.reset(new EpochSimulation(pData, pModel));
			}
			if (needChain)
			{
				pSim->clearChain();
			}
			stream->reseed(task.seed);
			simulatePeriod(pSim.get(), pData, pModel, specs, task.group,
				task.period, &statistic, &score);
			size_t offset = (size_t) task.column * dim;
			std::copy(statistic.begin(), statistic.end(),
				rfra[task.sim] + offset);
			if (deriv)
			{
				std::copy(score.begin(), score.end(),
					rscores[task.sim] + offset);
			}
			if (returnActorStatistics)
			{
				State state(pSim.get());
				StatisticCalculator calculator(pData, pModel, &state,
					task.period, true);
				int actors = pData->rDependentVariableData()[0]->n();
				out.actorStatistics.resize(actorEffects.size());
				for (unsigned e = 0; e < actorEffects.size(); e++)
				{
					const double * values =
						calculator.actorStatistics(actorEffects[e]);
					out.actorStatistics[e].assign(values, values + actors);
				}
			}
			if (conditional)
			{
				rntim[task.sim][task.column] = pSim->time();
			}
			if (returnDeps)
			{
				copySimulatedValues(pSim.get(), &out.values);
			}
			if (returnLoglik)
			{
				pSim->simpleRates(pModel->simpleRates());
				rlogliks[task.sim][task.column] = pSim->calculateLikelihood();
			}
			if (keepChain)
			{
				out.pChain.reset(pSim->releaseChain());
			}
		};
	});
	if (workers.failed())
	{
		UNPROTECT(1);
		workers.rethrowFirst();
	}

	/* the R objects, per simulation as in forwardModel */
	int nVariables = (*pGroupData)[0]->rDependentVariableData().size();
	int objEffects = 0;
	for (int sim = 0; sim < nsims; sim++)
	{
		SEXP one = VECTOR_ELT(ans, sim);
		if (returnDeps)
		{
			/* sims[[group]][[variable]][[period]] */
			SET_VECTOR_ELT(one, 3, allocateSims(*pGroupData));
		}
		if (returnSeeds)
		{
			SET_VECTOR_ELT(one, 4,
				Rf_allocVector(REALSXP, 2 * (size_t) totObservations));
		}
		for (int e = 0; e < 3; e++)
		{
			bool wanted = (e == 0 && returnChains) ||
				(e == 1 && returnChangeContributions) ||
				(e == 2 && returnActorStatistics);
			if (!wanted)
			{
				continue;
			}
			/* chains, changeContributions, actorStats [[group]][[period]] */
			SEXP lists = PROTECT(Rf_allocVector(VECSXP, nGroups));
			if (e == 2)
			{
				objEffects = Rf_length(createRObjectAttributes(EFFECTSLIST,
					lists));
			}
			for (int group = 0; group < nGroups; group++)
			{
				int periods = (*pGroupData)[group]->observationCount() - 1;
				SEXP groupList = Rf_allocVector(VECSXP, periods);
				SET_VECTOR_ELT(lists, group, groupList);
				if (e == 2)
				{
					for (int p = 0; p < periods; p++)
					{
						SET_VECTOR_ELT(groupList, p,
							Rf_allocVector(VECSXP, objEffects));
					}
				}
			}
			SET_VECTOR_ELT(one, e == 0 ? 5 : (e == 1 ? 7 : 8), lists);
			UNPROTECT(1);
		}
	}
	for (size_t k = 0; k < tasks.size(); k++)
	{
		const Task & task = tasks[k];
		TaskOutput & out = outputs[k];
		SEXP one = VECTOR_ELT(ans, task.sim);
		if (returnDeps)
		{
			SEXP groupSims = VECTOR_ELT(VECTOR_ELT(one, 3), task.group);
			for (unsigned i = 0; i < out.values.size() &&
				(int) i < nVariables; i++)
			{
				SET_VECTOR_ELT(VECTOR_ELT(groupSims, i), task.period,
					simulatedValuesToSexp(out.values[i]));
			}
		}
		if (returnSeeds)
		{
			double * seeds = REAL(VECTOR_ELT(one, 4));
			seeds[2 * task.column] = (double) (task.seed >> 32);
			seeds[2 * task.column + 1] = (double) (task.seed & 0xffffffffu);
		}
		if (returnChains)
		{
			SEXP chain = returnDataFrame ?
				getChainDFPlus(*out.pChain, false) : getChainList(*out.pChain);
			SET_VECTOR_ELT(VECTOR_ELT(VECTOR_ELT(one, 5), task.group),
				task.period, chain);
		}
		if (returnChangeContributions)
		{
			SET_VECTOR_ELT(VECTOR_ELT(VECTOR_ELT(one, 7), task.group),
				task.period,
				getChangeContributionsList(*out.pChain, EFFECTSLIST));
		}
		if (returnActorStatistics)
		{
			SEXP periodStats = VECTOR_ELT(VECTOR_ELT(VECTOR_ELT(one, 8),
				task.group), task.period);
			for (unsigned e = 0; e < out.actorStatistics.size(); e++)
			{
				const vector<double> & values = out.actorStatistics[e];
				SEXP actorStatsValues = Rf_allocVector(REALSXP, values.size());
				SET_VECTOR_ELT(periodStats, e, actorStatsValues);
				std::copy(values.begin(), values.end(), REAL(actorStatsValues));
			}
		}
		if (addChainToStore)
		{
			pModel->chainStore(*out.pChain, task.column);
		}
		out = TaskOutput();
	}
	UNPROTECT(1);
	return ans;
}

/** Does some MH steps for a specified group and period.
 * Designed to be used for parallel processing, and currently the only
 * function available. Loop is always constructed in R. Probably would be
 * better to do it in C unless parallel processing.
 */
SEXP mlPeriod(SEXP DERIV, SEXP DATAPTR, SEXP MODELPTR, SEXP EFFECTSLIST,
	SEXP THETA, SEXP GROUP, SEXP PERIOD,
	SEXP NRUNMH, SEXP ADDCHAINTOSTORE,
	SEXP RETURNDATAFRAME, SEXP RETURNDEPS, SEXP RETURNCHAINS,
	SEXP RETURNLOGLIK)
{
	/* do some MH steps and return the scores and derivs of the chain at the
	   end, and the calculated log likelihood if asked for */

	/* get hold of the data vector */
	vector<Data *> * pGroupData = (vector<Data *> *)
		R_ExternalPtrAddr(DATAPTR);

	int group = Rf_asInteger(GROUP) - 1;
	int period = Rf_asInteger(PERIOD) - 1;
	int groupPeriod = periodFromStart(*pGroupData, group, period);

	/* get hold of the data object */
	Data * pData = (*pGroupData)[group];

	/* get hold of the model object */
	Model * pModel = (Model *) R_ExternalPtrAddr(MODELPTR);

	/* update the parameters */
	updateParameters(EFFECTSLIST, THETA, pGroupData, pModel);

	/* create the ML simulation object (freed also on exceptions), with the
	   settings from the model and a copy of the period's last stored chain */
	std::unique_ptr<MLSimulation> pMLSimulation(
		new MLSimulation(pData, pModel));
	Chain * pChain = pModel->rChainStore(groupPeriod).back();
	setUpMLSimulation(pMLSimulation.get(), pModel, groupPeriod,
		pModel->currentPermutationLength(period), pChain);

	int addChainToStore = 0;
	if (!Rf_isNull(ADDCHAINTOSTORE))
	{
		addChainToStore = Rf_asInteger(ADDCHAINTOSTORE);
	}
	// prepare to recreate after the simulation
	if (!addChainToStore)
	{
		pModel->deleteLastChainStore(groupPeriod);
	}

	int returnDeps = 0;
	if (!Rf_isNull(RETURNDEPS))
	{
		returnDeps = Rf_asInteger(RETURNDEPS);
	}
	int returnChains = 0;
	if (!Rf_isNull(RETURNCHAINS))
	{
		returnChains = Rf_asInteger(RETURNCHAINS);
	}
	int returnDataFrame = 0;
	if (!Rf_isNull(RETURNDATAFRAME))
	{
		returnDataFrame = Rf_asInteger(RETURNDATAFRAME);
	}

	int deriv = Rf_asInteger(DERIV);
	int returnLoglik = 0;
	if (!Rf_isNull(RETURNLOGLIK))
	{
		returnLoglik = Rf_asInteger(RETURNLOGLIK);
	}

	// get the value from .Random.seed into memory
	GetRNGstate();

	/* nrunMH MH steps, then the scores and derivatives of the chain; the
	   flags are also left on the model, as before */
	int nrunMH = Rf_asInteger(NRUNMH);
	pModel->numberMLSteps(nrunMH);
	pModel->needScores(true);
	pModel->needDerivatives(deriv);
	runMLSteps(pMLSimulation.get(), period, nrunMH, true, deriv);

	double loglik = 0;
	if (returnLoglik)
	{
		loglik =
			pMLSimulation->calculateLikelihood();
	}

 	/* store chain on Model */
	finishMLChain(pMLSimulation.get());
	pModel->chainStore(*pMLSimulation->pChain(), groupPeriod);

	/* and current permutation length */
	pModel->currentPermutationLength(period,
		pMLSimulation->currentPermutationLength());

	/* get hold of the statistics for accept and reject */
	const vector < DependentVariable * > & rVariables =
		pMLSimulation->rVariables();
	int numberVariables = rVariables.size();

	SEXP accepts;
	PROTECT(accepts = Rf_allocMatrix(INTSXP, numberVariables, NBRTYPES));
	SEXP rejects;
	PROTECT(rejects = Rf_allocMatrix(INTSXP, numberVariables, NBRTYPES));
	SEXP aborts;
	PROTECT(aborts = Rf_allocVector(INTSXP, NBRTYPES));
	copyMLCounts(pMLSimulation.get(), INTEGER(accepts), INTEGER(rejects),
		INTEGER(aborts));

	/* sims will be the returned chain */
	SEXP sims = PROTECT(Rf_allocVector(VECSXP, 1));
	/* theseDeps will be the returned dependent variables */
	SEXP theseDeps = PROTECT(Rf_allocVector(VECSXP, numberVariables));
	int nProtects = 5;

	if (returnDeps)
	{
		// get simulated last state
		pMLSimulation->gotoLastState();
		for (int i = 0; i < numberVariables; i++)
		{
			SET_VECTOR_ELT(theseDeps, i, var_to_sexp(rVariables[i]));
		}
	}

	// get chain
	if (returnChains)
	{
		// The returned objects are freshly allocated, so no Rf_duplicate
		// is needed (it only doubled the memory used).
		SEXP theseValues;
		if (returnDataFrame)
		{
			PROTECT(theseValues =
				getChainDFPlus(*(pMLSimulation->pChain()), false));
		}
		else
		{
			PROTECT(theseValues =
				getChainList(*(pMLSimulation->pChain())));
		}
		nProtects++;
		SET_VECTOR_ELT(sims, 0, theseValues);
	}

	/* ans will be the return value */
	SEXP ans;

	{
		/* count up the total number of parameters */
		int dim = parameterCount(EFFECTSLIST);

		/* dff will hold the return values of the derivatives */
		SEXP dff = R_NilValue;
		double *rdff = 0;
		if (deriv)
		{
			PROTECT(dff = Rf_allocVector(REALSXP, dim * dim));
			nProtects++;
			rdff = REAL(dff);
			for (int i = 0; i < Rf_length(dff); i++)
			{
				rdff[i] = 0.0;
			}
		}
		/* collect the scores and derivatives */
		vector<double> derivs(dim * dim);
		vector<double> score(dim);

		getScores(EFFECTSLIST, 	period, group, pMLSimulation.get(),
			&derivs, &score);

		/* fra will contain the scores and must be initialised
		   to 0. Use rfra to reduce function evaluations. */
		SEXP fra;
		double * rfra;
		PROTECT(fra = Rf_allocVector(REALSXP, dim));
		nProtects++;
		rfra = REAL(fra);
		for (int i = 0; i < Rf_length(fra); i++)
		{
			rfra[i] = 0;
		}
		/* fill up vectors for  return value list */
		for (unsigned effectNo = 0; effectNo < score.size();
			 effectNo++)
		{
			rfra[effectNo] = score[effectNo];
		}
		if (deriv)
		{
			for (unsigned ii = 0; ii < derivs.size(); ii++)
			{
				rdff[ii] = derivs[ii];
			}
		}
		PROTECT(ans = Rf_allocVector(VECSXP, 12));
		nProtects++;

		/* set up the return object */
		if (deriv)
		{
			SET_VECTOR_ELT(ans, 6, dff);
		}
		if (returnChains)
		{
			SET_VECTOR_ELT(ans, 5, sims);/* not done in phase 2 !!!!test this*/
		}
		SET_VECTOR_ELT(ans, 0, fra);
		SET_VECTOR_ELT(ans, 7, accepts);
		SET_VECTOR_ELT(ans, 8, rejects);
		SET_VECTOR_ELT(ans, 9, aborts);
		SET_VECTOR_ELT(ans, 10, Rf_ScalarReal(loglik));
		SET_VECTOR_ELT(ans, 11, theseDeps);

//	Rf_PrintValue(getChainDF(*pChain, true));
	}

	PutRNGstate();
	UNPROTECT(nProtects);
	return(ans);
}

/**
 * Phase 3 of maximum likelihood estimation with NCHAINS independent chains
 * per period, run in THREADS threads (the calling thread included).
 *
 * Runs NSIMS iterations: iteration b uses chain b %% NCHAINS of every period
 * (row of CALLGRID: group, period, 1-based), and does for it what mlPeriod
 * does (a new MLSimulation on a copy of the chain, NRUNMH[row] MH steps, the
 * scores and derivatives of the resulting chain, which becomes the chain's
 * next state, and with RETURNLOGLIK its log likelihood, with RETURNCHAINS the
 * chain itself (as list or, RETURNDATAFRAME, data frame as mlPeriod returns
 * it).
 *
 * With INIT the NCHAINS chains of a period are copies of the last stored one,
 * which is removed; otherwise they are the last NCHAINS stored ones (left
 * there by the previous call). At the end the NCHAINS chains are stored.
 * With ADDCHAINTOSTORE (as mlPeriod) the store keeps every chain: nothing is
 * removed, and at the end the resulting chain of every iteration is appended,
 * in the order of the iterations. Then the last NCHAINS stored chains are the
 * current states of the NCHAINS chains if NSIMS >= NCHAINS, and the next call
 * continues from them.
 *
 * Every (period, chain) is one task, with its own random stream seeded from
 * R's generator before any thread starts, so the results depend on the R
 * seed, NCHAINS and the iterations per call, not on the number of threads.
 *
 * CHAINSPERROW (NULL, or an integer vector of length rows; phases 1 and 2
 * with nbrNodes > number of periods): instead of the above, every iteration
 * runs all CHAINSPERROW[row] chains of every row, and the result of the row
 * is the average over its chains of the derivatives and, with AVERAGESCORES
 * (phase 2), of the scores; without it (phase 1) the scores are those of
 * chain 0, so that their variance is that of one chain, as phase 2 expects.
 * The counts, simulated values, log likelihood and returned chain are those
 * of chain 0. The chains of a row are the last ones stored (as many as there
 * are, up to CHAINSPERROW[row]), filled up with copies of the last stored
 * one, and are stored again at the end in the same order. NCHAINS, INIT and
 * ADDCHAINTOSTORE must be 1, FALSE and FALSE.
 *
 * Returns list(fra, derivs, accepts, rejects, aborts, sims, logliks, chains),
 * each a list of NSIMS elements; fra[[b]] is a dim x rows matrix, derivs[[b]] (NULL if
 * !DERIV) a list of rows derivative vectors as from mlPeriod, accepts[[b]]
 * etc. lists of rows matrices as from mlPeriod, sims[[b]] (NULL if
 * !RETURNDEPS) a list of rows lists of simulated variables, logliks[[b]]
 * (NULL if !RETURNLOGLIK) a vector of rows log likelihoods, chains[[b]]
 * (NULL if !RETURNCHAINS) a list of rows chains.
 */
SEXP mlChainsThreaded(SEXP DERIV, SEXP DATAPTR, SEXP MODELPTR,
	SEXP EFFECTSLIST, SEXP THETA, SEXP CALLGRID, SEXP NRUNMH, SEXP NSIMS,
	SEXP NCHAINS, SEXP THREADS, SEXP INIT, SEXP RETURNDEPS, SEXP RETURNLOGLIK,
	SEXP RETURNCHAINS, SEXP RETURNDATAFRAME, SEXP ADDCHAINTOSTORE,
	SEXP CHAINSPERROW, SEXP AVERAGESCORES)
{
	vector<Data *> * pGroupData = (vector<Data *> *) R_ExternalPtrAddr(DATAPTR);
	Model * pModel = (Model *) R_ExternalPtrAddr(MODELPTR);
	int deriv = Rf_asInteger(DERIV);
	int nsims = Rf_asInteger(NSIMS);
	bool averaging = !Rf_isNull(CHAINSPERROW);
	bool averageScores = averaging && Rf_asLogical(AVERAGESCORES) == TRUE;
	int nChains = Rf_asInteger(NCHAINS);
	int nThreads = Rf_asInteger(THREADS);
	bool init = Rf_asLogical(INIT) == TRUE;
	bool returnDeps = Rf_asLogical(RETURNDEPS) == TRUE;
	bool returnLoglik = sexp_to_int(RETURNLOGLIK, 0) == 1;
	bool returnChains = sexp_to_int(RETURNCHAINS, 0) == 1;
	bool returnDataFrame = sexp_to_int(RETURNDATAFRAME, 0) == 1;
	bool addChainToStore = sexp_to_int(ADDCHAINTOSTORE, 0) == 1;
	bool keepChains = returnChains || addChainToStore;
	if (nsims < 1 || nsims == NA_INTEGER || nChains < 1 ||
		nChains == NA_INTEGER)
	{
		throw std::invalid_argument("mlChainsThreaded: nsims or nchains < 1");
	}
	if (nThreads < 1 || nThreads == NA_INTEGER)
	{
		nThreads = 1;
	}
	int nRows = Rf_nrows(CALLGRID);
	const int * callGrid = INTEGER(CALLGRID);
	const int * nrunMH = INTEGER(NRUNMH);
	if (Rf_length(NRUNMH) < nRows)
	{
		throw std::invalid_argument("mlChainsThreaded: nrunMH too short");
	}
	// chains per row in the averaging mode; maxChains: results per (b, row)
	vector<int> chainsPerRow(nRows, 1);
	int maxChains = 1;
	if (averaging)
	{
		if (Rf_length(CHAINSPERROW) != nRows || nChains != 1 || init ||
			addChainToStore)
		{
			throw std::invalid_argument(
				"mlChainsThreaded: wrong use of chainsPerRow");
		}
		const int * m = INTEGER(CHAINSPERROW);
		for (int r = 0; r < nRows; r++)
		{
			if (m[r] < 1 || m[r] == NA_INTEGER)
			{
				throw std::invalid_argument(
					"mlChainsThreaded: chainsPerRow < 1");
			}
			chainsPerRow[r] = m[r];
			maxChains = std::max(maxChains, m[r]);
		}
	}

	updateParameters(EFFECTSLIST, THETA, pGroupData, pModel);
	pModel->needScores(false);
	pModel->needDerivatives(false);

	vector<MLScoreSpec> specs;
	parseMLScoreSpecs(EFFECTSLIST, &specs);
	int dim = specs.size();
	int numberVariables = 0;

	// per row: the period's data and settings, and its chains
	struct Row
	{
		int group;
		int period;
		int groupPeriod;
		Data * pData;
		double permutationLength;
		vector<Chain *> chains;
	};
	vector<Row> rows(nRows);
	vector<int> variableCounts(nRows, 0);
	for (int r = 0; r < nRows; r++)
	{
		Row & row = rows[r];
		row.group = callGrid[r] - 1;
		row.period = callGrid[nRows + r] - 1;
		row.groupPeriod = periodFromStart(*pGroupData, row.group, row.period);
		row.pData = (*pGroupData)[row.group];
		row.permutationLength = pModel->currentPermutationLength(row.period);
		variableCounts[r] = row.pData->rDependentVariableData().size();
		vector<Chain *> & store = pModel->rChainStore(row.groupPeriod);
		if (averaging)
		{
			// the last stored chains (up to chainsPerRow), filled up with
			// copies of the last one
			if (store.empty())
			{
				throw std::logic_error("mlChainsThreaded: no stored chain");
			}
			int have = std::min((int) store.size(), chainsPerRow[r]);
			row.chains.assign(store.end() - have, store.end());
			store.erase(store.end() - have, store.end());
			Chain * pLast = row.chains.back();
			while ((int) row.chains.size() < chainsPerRow[r])
			{
				row.chains.push_back(pLast->copyChain());
			}
		}
		else if (init)
		{
			if (store.empty())
			{
				throw std::logic_error("mlChainsThreaded: no stored chain");
			}
			for (int k = 0; k < nChains; k++)
			{
				row.chains.push_back(store.back()->copyChain());
			}
			if (!addChainToStore)
			{
				pModel->deleteLastChainStore(row.groupPeriod);
			}
		}
		else
		{
			if ((int) store.size() < nChains)
			{
				throw std::logic_error("mlChainsThreaded: too few stored chains");
			}
			if (addChainToStore)
			{
				for (int k = 0; k < nChains; k++)
				{
					row.chains.push_back(
						store[store.size() - nChains + k]->copyChain());
				}
			}
			else
			{
				row.chains.assign(store.end() - nChains, store.end());
				store.erase(store.end() - nChains, store.end());
			}
		}
	}

	// tasks (row, chain) with seeds from R's generator, on this thread
	struct Task
	{
		int row;
		int chain;
		std::uint64_t seed;
		double permutationLength;
	};
	vector<Task> tasks;
	GetRNGstate();
	for (int r = 0; r < nRows; r++)
	{
		int nTasks = averaging ? chainsPerRow[r] : std::min(nChains, nsims);
		for (int k = 0; k < nTasks; k++)
		{
			Task task = {r, k, drawTaskSeed(), rows[r].permutationLength};
			tasks.push_back(task);
		}
	}
	PutRNGstate();

	// results per (iteration, row, chain in the averaging mode); the result
	// of (b, row) is at resultIndex(b, row, 0)
	auto resultIndex = [&](int b, int r, int k)
	{
		return ((size_t) b * nRows + r) * maxChains + (averaging ? k : 0);
	};
	size_t nResults = (size_t) nsims * nRows * maxChains;
	vector<vector<double> > scores(nResults);
	vector<vector<double> > derivatives(deriv ? nResults : 0);
	vector<vector<int> > accepts(nResults), rejects(nResults);
	vector<vector<int> > aborts(nResults);
	vector<vector<SimulatedValues> > values(returnDeps ? nResults : 0);
	vector<double> logliks(returnLoglik ? nResults : 0, 0.0);
	vector<std::unique_ptr<Chain> > chainsOut(keepChains ? nResults : 0);

	WorkerPool workers;
	workers.runTasks(nThreads, tasks.size(), [&]()
	{
		return [&,
			stream = std::unique_ptr<ThreadRandomStream>(
				new ThreadRandomStream(0)),
			derivs = vector<double>(dim * dim),
			score = vector<double>(dim)](size_t t) mutable
		{
			Task & task = tasks[t];
			Row & row = rows[task.row];
			Chain *& pCurrent = row.chains[task.chain];
			stream->reseed(task.seed);
			// in the averaging mode every chain runs every iteration, and
			// only chain 0 gives the counts, values, log likelihood and chain
			bool first = !averaging || task.chain == 0;
			int bStart = averaging ? 0 : task.chain;
			int bStep = averaging ? 1 : nChains;
			for (int b = bStart; b < nsims; b += bStep)
			{
				if (workers.failed())
				{
					break;
				}
				// as mlPeriod
				std::unique_ptr<MLSimulation> pSim(
					new MLSimulation(row.pData, pModel));
				setUpMLSimulation(pSim.get(), pModel, row.groupPeriod,
					task.permutationLength, pCurrent);
				runMLSteps(pSim.get(), row.period, nrunMH[task.row], true,
					deriv);
				size_t res = resultIndex(b, task.row, task.chain);
				if (returnLoglik && first)
				{
					logliks[res] = pSim->calculateLikelihood();
				}
				finishMLChain(pSim.get());
				delete pCurrent;
				pCurrent = pSim->pChain()->copyChain();
				task.permutationLength = pSim->currentPermutationLength();

				int nv = pSim->rVariables().size();
				if (first)
				{
					accepts[res].assign(nv * NBRTYPES, 0);
					rejects[res].assign(nv * NBRTYPES, 0);
					aborts[res].assign(NBRTYPES, 0);
					copyMLCounts(pSim.get(), accepts[res].data(),
						rejects[res].data(), aborts[res].data());
				}
				if (returnDeps && first)
				{
					pSim->gotoLastState();
					copySimulatedValues(pSim.get(), &values[res]);
				}
				std::fill(derivs.begin(), derivs.end(), 0.0);
				std::fill(score.begin(), score.end(), 0.0);
				computeMLScores(specs, row.period, row.group, pSim.get(),
					&derivs, &score);
				scores[res] = score;
				if (deriv)
				{
					derivatives[res] = derivs;
				}
				if (keepChains && first)
				{
					chainsOut[res].reset(pSim->releaseChain());
				}
			}
		};
	});

	// averaging mode: the result of (b, row) is the mean over the row's
	// chains of the derivatives and (AVERAGESCORES) of the scores
	if (averaging && !workers.failed())
	{
		for (int b = 0; b < nsims; b++)
		{
			for (int r = 0; r < nRows; r++)
			{
				int m = chainsPerRow[r];
				if (m < 2)
				{
					continue;
				}
				size_t res0 = resultIndex(b, r, 0);
				for (int k = 1; k < m; k++)
				{
					size_t res = resultIndex(b, r, k);
					if (averageScores)
					{
						for (size_t i = 0; i < scores[res0].size(); i++)
						{
							scores[res0][i] += scores[res][i];
						}
					}
					if (deriv)
					{
						for (size_t i = 0; i < derivatives[res0].size(); i++)
						{
							derivatives[res0][i] += derivatives[res][i];
						}
					}
				}
				if (averageScores)
				{
					for (double & s : scores[res0])
					{
						s /= m;
					}
				}
				if (deriv)
				{
					for (double & d : derivatives[res0])
					{
						d /= m;
					}
				}
			}
		}
	}

	// store the chains (also after an error, so the model stays usable) and
	// the mean of the adapted permutation lengths; with addChainToStore the
	// chain of every iteration, in the order of the iterations
	for (int r = 0; r < nRows; r++)
	{
		if (addChainToStore)
		{
			for (int b = 0; b < nsims; b++)
			{
				const std::unique_ptr<Chain> & pChain =
					chainsOut[resultIndex(b, r, 0)];
				if (pChain)
				{
					pModel->chainStore(*pChain, rows[r].groupPeriod);
				}
			}
		}
		for (size_t k = 0; k < rows[r].chains.size(); k++)
		{
			if (!addChainToStore)
			{
				pModel->chainStore(*rows[r].chains[k], rows[r].groupPeriod);
			}
			delete rows[r].chains[k];
		}
		double sum = 0;
		int count = 0;
		for (unsigned t = 0; t < tasks.size(); t++)
		{
			if (tasks[t].row == r)
			{
				sum += tasks[t].permutationLength;
				count++;
			}
		}
		if (count > 0)
		{
			pModel->currentPermutationLength(rows[r].period, sum / count);
		}
	}
	workers.rethrowFirst();

	for (int r = 0; r < nRows; r++)
	{
		numberVariables = std::max(numberVariables, variableCounts[r]);
	}
	SEXP ans = PROTECT(Rf_allocVector(VECSXP, 8));
	SEXP fras = PROTECT(Rf_allocVector(VECSXP, nsims));
	SEXP dffs = PROTECT(Rf_allocVector(VECSXP, nsims));
	SEXP accs = PROTECT(Rf_allocVector(VECSXP, nsims));
	SEXP rejs = PROTECT(Rf_allocVector(VECSXP, nsims));
	SEXP abts = PROTECT(Rf_allocVector(VECSXP, nsims));
	SEXP simss = PROTECT(Rf_allocVector(VECSXP, nsims));
	SEXP lls = PROTECT(Rf_allocVector(VECSXP, nsims));
	SEXP chs = PROTECT(Rf_allocVector(VECSXP, nsims));
	for (int b = 0; b < nsims; b++)
	{
		SEXP fra = Rf_allocMatrix(REALSXP, dim, nRows);
		SET_VECTOR_ELT(fras, b, fra);
		SEXP acc = Rf_allocVector(VECSXP, nRows);
		SET_VECTOR_ELT(accs, b, acc);
		SEXP rej = Rf_allocVector(VECSXP, nRows);
		SET_VECTOR_ELT(rejs, b, rej);
		SEXP abt = Rf_allocVector(VECSXP, nRows);
		SET_VECTOR_ELT(abts, b, abt);
		SEXP dff = R_NilValue;
		if (deriv)
		{
			dff = Rf_allocVector(VECSXP, nRows);
			SET_VECTOR_ELT(dffs, b, dff);
		}
		SEXP sims = R_NilValue;
		if (returnDeps)
		{
			sims = Rf_allocVector(VECSXP, nRows);
			SET_VECTOR_ELT(simss, b, sims);
		}
		if (returnLoglik)
		{
			SEXP ll = Rf_allocVector(REALSXP, nRows);
			SET_VECTOR_ELT(lls, b, ll);
			for (int r = 0; r < nRows; r++)
			{
				REAL(ll)[r] = logliks[resultIndex(b, r, 0)];
			}
		}
		SEXP ch = R_NilValue;
		if (returnChains)
		{
			ch = Rf_allocVector(VECSXP, nRows);
			SET_VECTOR_ELT(chs, b, ch);
		}
		for (int r = 0; r < nRows; r++)
		{
			size_t res = resultIndex(b, r, 0);
			std::copy(scores[res].begin(), scores[res].end(),
				REAL(fra) + (size_t) r * dim);
			int nv = variableCounts[r];
			SEXP a = Rf_allocMatrix(INTSXP, nv, NBRTYPES);
			SET_VECTOR_ELT(acc, r, a);
			std::copy(accepts[res].begin(), accepts[res].end(), INTEGER(a));
			SEXP j = Rf_allocMatrix(INTSXP, nv, NBRTYPES);
			SET_VECTOR_ELT(rej, r, j);
			std::copy(rejects[res].begin(), rejects[res].end(), INTEGER(j));
			SEXP o = Rf_allocVector(INTSXP, NBRTYPES);
			SET_VECTOR_ELT(abt, r, o);
			std::copy(aborts[res].begin(), aborts[res].end(), INTEGER(o));
			if (deriv)
			{
				SEXP d = Rf_allocVector(REALSXP, dim * dim);
				SET_VECTOR_ELT(dff, r, d);
				std::copy(derivatives[res].begin(), derivatives[res].end(),
					REAL(d));
			}
			if (returnDeps)
			{
				SEXP deps = Rf_allocVector(VECSXP, nv);
				SET_VECTOR_ELT(sims, r, deps);
				for (int i = 0; i < nv && i < (int) values[res].size(); i++)
				{
					SET_VECTOR_ELT(deps, i,
						simulatedValuesToSexp(values[res][i]));
				}
				vector<SimulatedValues>().swap(values[res]);
			}
			if (returnChains)
			{
				SET_VECTOR_ELT(ch, r, returnDataFrame ?
					getChainDFPlus(*chainsOut[res], false) :
					getChainList(*chainsOut[res]));
				chainsOut[res].reset();
			}
		}
	}
	SET_VECTOR_ELT(ans, 0, fras);
	SET_VECTOR_ELT(ans, 1, dffs);
	SET_VECTOR_ELT(ans, 2, accs);
	SET_VECTOR_ELT(ans, 3, rejs);
	SET_VECTOR_ELT(ans, 4, abts);
	SET_VECTOR_ELT(ans, 5, simss);
	if (returnLoglik)
	{
		SET_VECTOR_ELT(ans, 6, lls);
	}
	if (returnChains)
	{
		SET_VECTOR_ELT(ans, 7, chs);
	}
	UNPROTECT(9);
	return ans;
}

// ----------------------------------------------------------------------------
// Bayesian estimation (multi_siena): all rows (group, period) in one call
// ----------------------------------------------------------------------------

/**
 * MH steps for the Bayesian estimation (multi_siena): NRUNMH[row] steps on
 * the last stored chain of every row (group, period) of CALLGRID, with the
 * parameters THETAMAT[group, ]. This is what mlPeriod does for each row in
 * turn, without scores, derivatives or likelihood, which multi_siena does not
 * use here; the chain that results replaces the stored one.
 *
 * With THREADS <= 1 the rows run in order with R's random numbers, giving
 * the same chains as calling mlPeriod row by row. With THREADS > 1 the rows
 * run in threads, each with its own random stream seeded from R's generator
 * in row order, so the results depend on the seed but not on the number of
 * threads.
 *
 * MEMBER = c(member, nMembers) selects the stored chain of each row (see
 * bayesChainIndex); c(0, 1) is the last one. If CALLGRID has a third column
 * (member, 1-based), the rows of all members of the population run in one
 * call, THETAMAT having the rows of all members, member by member (see
 * buildBayesRows); MEMBER then gives only nMembers.
 *
 * Returns list(accepts, rejects, aborts), each a list with one element per
 * row, as from mlPeriod.
 */
SEXP bayesChainSteps(SEXP DATAPTR, SEXP MODELPTR, SEXP EFFECTSLIST,
	SEXP THETAMAT, SEXP CALLGRID, SEXP NRUNMH, SEXP THREADS, SEXP MEMBER)
{
	Model * pModel = (Model *) R_ExternalPtrAddr(MODELPTR);
	int nRows = Rf_nrows(CALLGRID);
	int nThreads = Rf_asInteger(THREADS);
	if (nThreads == NA_INTEGER || nThreads < 1)
	{
		nThreads = 1;
	}
	if (Rf_length(NRUNMH) < nRows)
	{
		throw std::invalid_argument("bayesChainSteps: nrunMH too short");
	}
	const int * nrunMH = INTEGER(NRUNMH);

	vector<BayesRow> rows;
	buildBayesRows(DATAPTR, MODELPTR, EFFECTSLIST, THETAMAT, CALLGRID, MEMBER,
		&rows,
		[&](MLSimulation * pSim, const BayesRow & row)
		{
			const vector<Chain *> & rStore =
				pModel->rChainStore(row.groupPeriod);
			setUpMLSimulation(pSim, pModel, row.groupPeriod,
				pModel->currentPermutationLength(row.period),
				rStore[bayesChainIndex(rStore, MEMBER, row)]);
		});
	// no scores or derivatives
	pModel->needScores(false);
	pModel->needDerivatives(false);

	if (nThreads <= 1)
	{
		GetRNGstate();
		for (int r = 0; r < nRows; r++)
		{
			BayesRow & row = rows[r];
			MLSimulation * pSim = row.pSim.get();
			// the permutation length is per period, shared by the groups:
			// each row continues from the one before it, as in mlPeriod
			pSim->currentPermutationLength(
				pModel->currentPermutationLength(row.period));
			pModel->numberMLSteps(nrunMH[r]);
			runMLSteps(pSim, row.period, nrunMH[r], false, false);
			finishMLChain(pSim);
			bayesReplaceChain(pModel, row.groupPeriod,
				bayesChainIndex(pModel->rChainStore(row.groupPeriod), MEMBER, row),
				*pSim->pChain());
			pModel->currentPermutationLength(row.period,
				pSim->currentPermutationLength());
		}
		PutRNGstate();
	}
	else
	{
		vector<std::uint64_t> seeds(nRows);
		GetRNGstate();
		for (int r = 0; r < nRows; r++)
		{
			seeds[r] = drawTaskSeed();
		}
		PutRNGstate();
		if (nRows > 0)
		{
			pModel->numberMLSteps(nrunMH[nRows - 1]);
		}
		WorkerPool workers;
		workers.runTasks(nThreads, nRows, [&]()
		{
			return [&, stream = std::unique_ptr<ThreadRandomStream>(
				new ThreadRandomStream(0))](size_t r) mutable
			{
				stream->reseed(seeds[r]);
				MLSimulation * pSim = rows[r].pSim.get();
				runMLSteps(pSim, rows[r].period, nrunMH[r], false, false);
				finishMLChain(pSim);
			};
		});
		// the store is changed only when all rows succeeded
		workers.rethrowFirst();
		for (int r = 0; r < nRows; r++)
		{
			BayesRow & row = rows[r];
			bayesReplaceChain(pModel, row.groupPeriod,
				bayesChainIndex(pModel->rChainStore(row.groupPeriod), MEMBER, row),
				*row.pSim->pChain());
			pModel->currentPermutationLength(row.period,
				row.pSim->currentPermutationLength());
		}
	}

	SEXP ans = PROTECT(Rf_allocVector(VECSXP, 3));
	SEXP accs = Rf_allocVector(VECSXP, nRows);
	SET_VECTOR_ELT(ans, 0, accs);
	SEXP rejs = Rf_allocVector(VECSXP, nRows);
	SET_VECTOR_ELT(ans, 1, rejs);
	SEXP abts = Rf_allocVector(VECSXP, nRows);
	SET_VECTOR_ELT(ans, 2, abts);
	for (int r = 0; r < nRows; r++)
	{
		MLSimulation * pSim = rows[r].pSim.get();
		int nv = pSim->rVariables().size();
		SEXP a = Rf_allocMatrix(INTSXP, nv, NBRTYPES);
		SET_VECTOR_ELT(accs, r, a);
		SEXP j = Rf_allocMatrix(INTSXP, nv, NBRTYPES);
		SET_VECTOR_ELT(rejs, r, j);
		SEXP o = Rf_allocVector(INTSXP, NBRTYPES);
		SET_VECTOR_ELT(abts, r, o);
		copyMLCounts(pSim, INTEGER(a), INTEGER(j), INTEGER(o));
	}
	UNPROTECT(1);
	return ans;
}

/**
 * Log likelihoods for the Bayesian estimation (multi_siena): for every row
 * (group, period) of CALLGRID the log likelihood of its last stored chain
 * with the parameters THETAMAT[group, ], as getChainProbabilities (index 1,
 * no scores) gives it. No random numbers are used, so the result does not
 * depend on THREADS (the rows run in THREADS threads if > 1).
 * MEMBER selects the stored chain as in bayesChainSteps.
 * Returns a vector with one value per row; with GETSCORES list(that vector,
 * a dim x rows matrix of the scores of the rows), the scores as
 * getChainProbabilities gives them.
 */
SEXP bayesLoglik(SEXP DATAPTR, SEXP MODELPTR, SEXP EFFECTSLIST,
	SEXP THETAMAT, SEXP CALLGRID, SEXP THREADS, SEXP MEMBER, SEXP GETSCORES)
{
	Model * pModel = (Model *) R_ExternalPtrAddr(MODELPTR);
	int nRows = Rf_nrows(CALLGRID);
	int nThreads = Rf_asInteger(THREADS);
	if (nThreads == NA_INTEGER || nThreads < 1)
	{
		nThreads = 1;
	}
	vector<BayesRow> rows;
	buildBayesRows(DATAPTR, MODELPTR, EFFECTSLIST, THETAMAT, CALLGRID, MEMBER,
		&rows,
		[&](MLSimulation * pSim, const BayesRow & row)
		{
			const vector<Chain *> & rStore =
				pModel->rChainStore(row.groupPeriod);
			pSim->simpleRates(pModel->simpleRates());
			pSim->pChain(rStore[bayesChainIndex(rStore, MEMBER, row)]->copyChain());
		});
	bool getScores = sexp_to_int(GETSCORES, 0) == 1;
	int dim = parameterCount(EFFECTSLIST);
	vector<MLScoreSpec> specs;
	if (getScores)
	{
		parseMLScoreSpecs(EFFECTSLIST, &specs);
	}
	// as getChainProbabilities
	pModel->needScores(getScores);
	pModel->needDerivatives(false);
	pModel->numberMLSteps(0);

	SEXP ans = PROTECT(Rf_allocVector(REALSXP, nRows));
	double * loglik = REAL(ans);
	SEXP scores = PROTECT(getScores ?
		Rf_allocMatrix(REALSXP, dim, nRows) : R_NilValue);
	double * rscores = getScores ? REAL(scores) : 0;
	auto run = [&](size_t r)
	{
		rows[r].pSim->runEpoch(rows[r].period);
		loglik[r] = rows[r].pSim->calculateLikelihood();
		if (getScores)
		{
			vector<double> derivs(dim * dim);
			vector<double> score(dim);
			computeMLScores(specs, rows[r].period, rows[r].group,
				rows[r].pSim.get(), &derivs, &score);
			std::copy(score.begin(), score.end(), rscores + (size_t) r * dim);
		}
	};
	if (nThreads <= 1)
	{
		for (int r = 0; r < nRows; r++)
		{
			run(r);
		}
	}
	else
	{
		WorkerPool workers;
		workers.runTasks(nThreads, nRows, [&]()
		{
			// a stream, so that no thread touches R's generator
			return [&, stream = std::unique_ptr<ThreadRandomStream>(
				new ThreadRandomStream(0))](size_t r) mutable
			{
				run(r);
			};
		});
		workers.rethrowFirst();
	}
	if (getScores)
	{
		SEXP both = PROTECT(Rf_allocVector(VECSXP, 2));
		SET_VECTOR_ELT(both, 0, ans);
		SET_VECTOR_ELT(both, 1, scores);
		UNPROTECT(3);
		return both;
	}
	UNPROTECT(2);
	return ans;
}

/**
 * Adaptive direction sampling (multi_siena): appends NCOPIES copies of the
 * last stored chain of every row (group, period) of CALLGRID to its store,
 * so that there is one chain for every member of the population (see
 * bayesChainIndex).
 */
SEXP bayesCopyChains(SEXP DATAPTR, SEXP MODELPTR, SEXP CALLGRID, SEXP NCOPIES)
{
	vector<Data *> * pGroupData = (vector<Data *> *) R_ExternalPtrAddr(DATAPTR);
	Model * pModel = (Model *) R_ExternalPtrAddr(MODELPTR);
	int nRows = Rf_nrows(CALLGRID);
	const int * callGrid = INTEGER(CALLGRID);
	int nCopies = Rf_asInteger(NCOPIES);
	for (int r = 0; r < nRows; r++)
	{
		int group = callGrid[r] - 1;
		int period = callGrid[nRows + r] - 1;
		if (group < 0 || group >= (int) pGroupData->size())
		{
			throw std::invalid_argument("callGrid: invalid group");
		}
		int groupPeriod = periodFromStart(*pGroupData, group, period);
		vector<Chain *> & rStore = pModel->rChainStore(groupPeriod);
		if (rStore.empty())
		{
			throw std::logic_error("bayesCopyChains: no stored chain");
		}
		for (int k = 0; k < nCopies; k++)
		{
			rStore.push_back(rStore.back()->copyChain());
		}
	}
	return R_NilValue;
}

/**
 * Clears the chains that have been stored on a model for a particular period
 * from start,  Leave KEEP ones for reuse
 */
SEXP clearStoredChains(SEXP MODELPTR, SEXP KEEP, SEXP GROUPPERIOD)
{
	int keep = Rf_asInteger(KEEP);
	int groupPeriod = Rf_asInteger(GROUPPERIOD) - 1;

	/* get hold of the model object */
	Model * pModel = (Model *) R_ExternalPtrAddr(MODELPTR);
	pModel->clearChainStore(keep, groupPeriod);

	return R_NilValue;
}


/** Recalculates the probabilities for a stored chain
 * corresponding to a specific group and period and
 * (negative) index. (index 1 is final).
 */
SEXP getChainProbabilities(SEXP DATAPTR, SEXP MODELPTR,
	SEXP GROUP, SEXP PERIOD, SEXP INDEX, SEXP EFFECTSLIST, SEXP THETA,
	SEXP GETSCORES)
{
	/* need to make sure the parameters have been updated first */

	/* get hold of the data vector */
	vector<Data *> * pGroupData = (vector<Data *> *)
		R_ExternalPtrAddr(DATAPTR);

	int group = Rf_asInteger(GROUP) - 1;
	int period = Rf_asInteger(PERIOD) - 1;
	int groupPeriod = periodFromStart(*pGroupData, group, period);
	Data * pData = (*pGroupData)[group];
	/* get hold of the model object */
	Model * pModel = (Model *) R_ExternalPtrAddr(MODELPTR);

	/* update the parameters */
	updateParameters(EFFECTSLIST, THETA, pGroupData, pModel);

	// get chain for this period from model; check the index before
	// allocating anything (Rf_error does not run C++ destructors)
	// INDEX 1 is the last stored chain; INDEX < 1 (or NA) would read past
	// the end of the store
	int storeSize = pModel->rChainStore(groupPeriod).size();
	int index1 = Rf_asInteger(INDEX);
	int index = storeSize - index1;
	if (index1 == NA_INTEGER || index1 < 1 || index < 0)
	{
		Rf_error("index invalid");
	}

	/* create the ML simulation object (freed also on exceptions) */
	std::unique_ptr<MLSimulation> pMLSimulation(
		new MLSimulation(pData, pModel));

	pMLSimulation->simpleRates(pModel->simpleRates());

	Chain * pChain = pModel->rChainStore(groupPeriod)[index];
	// then copy the chain to the MLSimulation object. (deleting new one first)
	pMLSimulation->pChain(pChain->copyChain());

	int needScores = Rf_asInteger(GETSCORES);
	pModel->needScores(needScores);
	pModel->needDerivatives(false); // derivatives are never returned here

	/* set the number of steps to zero */
	pModel->numberMLSteps(0);

	/* run the epoch simulation for this period (do initialization) */
	pMLSimulation->runEpoch(period);

	SEXP ans;
	PROTECT(ans = Rf_allocVector(VECSXP, 3));

	double loglik = pMLSimulation->calculateLikelihood();

	SET_VECTOR_ELT(ans, 0, Rf_ScalarReal(loglik));

	if (needScores)
	{
		int dim = parameterCount(EFFECTSLIST);

		/* fra will contain the scores */
		SEXP fra;
		PROTECT(fra = Rf_allocVector(REALSXP, dim));
		double * rfra = REAL(fra);

		/* collect the scores (derivatives are computed but not returned;
		   the former 'if (deriv)' branches were dead code since deriv
		   was hard-coded to 0) */
		vector<double> derivs(dim * dim);
		vector<double> score(dim);
		getScores(EFFECTSLIST, 	period, group, pMLSimulation.get(),
			&derivs, &score);
		for (int effectNo = 0; effectNo < dim; effectNo++)
		{
			rfra[effectNo] = score[effectNo];
		}
		SET_VECTOR_ELT(ans, 1, fra);
		UNPROTECT(1);
	}

	UNPROTECT(1);
	return  ans;
}

/**
 * getChainProbabilities for every row (group, period; 1-based) of CALLGRID
 * and every index (1 = the last stored chain) in INDICES, with the
 * parameters THETA, run in THREADS threads (the calling thread included). No
 * random numbers are used, so the results are those of getChainProbabilities
 * called for each index and row, whatever THREADS is.
 *
 * Returns a list with one element per index, each a list with one element per
 * row: list(loglik, scores (NULL if !GETSCORES), NULL) as from
 * getChainProbabilities.
 */
SEXP chainLoglikThreaded(SEXP DATAPTR, SEXP MODELPTR, SEXP EFFECTSLIST,
	SEXP THETA, SEXP CALLGRID, SEXP INDICES, SEXP GETSCORES, SEXP THREADS)
{
	vector<Data *> * pGroupData = (vector<Data *> *) R_ExternalPtrAddr(DATAPTR);
	Model * pModel = (Model *) R_ExternalPtrAddr(MODELPTR);
	int nRows = Rf_nrows(CALLGRID);
	const int * callGrid = INTEGER(CALLGRID);
	int nIndices = Rf_length(INDICES);
	const int * indices = INTEGER(INDICES);
	bool getScores = Rf_asLogical(GETSCORES) == TRUE;
	int nThreads = Rf_asInteger(THREADS);
	if (nThreads == NA_INTEGER || nThreads < 1)
	{
		nThreads = 1;
	}

	updateParameters(EFFECTSLIST, THETA, pGroupData, pModel);
	int dim = parameterCount(EFFECTSLIST);
	vector<MLScoreSpec> specs;
	if (getScores)
	{
		parseMLScoreSpecs(EFFECTSLIST, &specs);
	}

	// the tasks (index, row), with the stored chain of each
	struct Task
	{
		int group;
		int period;
		const Chain * pChain;
	};
	vector<Task> tasks;
	for (int i = 0; i < nIndices; i++)
	{
		for (int r = 0; r < nRows; r++)
		{
			int group = callGrid[r] - 1;
			int period = callGrid[nRows + r] - 1;
			if (group < 0 || group >= (int) pGroupData->size())
			{
				throw std::invalid_argument("callGrid: invalid group");
			}
			const vector<Chain *> & rStore =
				pModel->rChainStore(periodFromStart(*pGroupData, group, period));
			int index = (int) rStore.size() - indices[i];
			if (indices[i] == NA_INTEGER || index < 0 ||
				index >= (int) rStore.size())
			{
				throw std::invalid_argument("index invalid");
			}
			Task task = {group, period, rStore[index]};
			tasks.push_back(task);
		}
	}

	// as getChainProbabilities
	pModel->needScores(getScores);
	pModel->needDerivatives(false);
	pModel->numberMLSteps(0);

	vector<double> logliks(tasks.size());
	vector<vector<double> > scores(getScores ? tasks.size() : 0);
	auto run = [&](size_t k)
	{
		const Task & task = tasks[k];
		std::unique_ptr<MLSimulation> pSim(
			new MLSimulation((*pGroupData)[task.group], pModel));
		pSim->simpleRates(pModel->simpleRates());
		pSim->pChain(task.pChain->copyChain());
		pSim->runEpoch(task.period);
		logliks[k] = pSim->calculateLikelihood();
		if (getScores)
		{
			vector<double> derivs(dim * dim);
			vector<double> score(dim);
			computeMLScores(specs, task.period, task.group, pSim.get(),
				&derivs, &score);
			scores[k] = score;
		}
	};
	if (nThreads <= 1)
	{
		for (size_t k = 0; k < tasks.size(); k++)
		{
			run(k);
		}
	}
	else
	{
		WorkerPool workers;
		workers.runTasks(nThreads, tasks.size(), [&]()
		{
			// a stream, so that no thread touches R's generator
			return [&, stream = std::unique_ptr<ThreadRandomStream>(
				new ThreadRandomStream(0))](size_t k) mutable
			{
				run(k);
			};
		});
		workers.rethrowFirst();
	}

	SEXP ans = PROTECT(Rf_allocVector(VECSXP, nIndices));
	for (int i = 0; i < nIndices; i++)
	{
		SEXP rows = Rf_allocVector(VECSXP, nRows);
		SET_VECTOR_ELT(ans, i, rows);
		for (int r = 0; r < nRows; r++)
		{
			size_t k = (size_t) i * nRows + r;
			SEXP one = Rf_allocVector(VECSXP, 3);
			SET_VECTOR_ELT(rows, r, one);
			SET_VECTOR_ELT(one, 0, Rf_ScalarReal(logliks[k]));
			if (getScores)
			{
				SEXP fra = Rf_allocVector(REALSXP, dim);
				SET_VECTOR_ELT(one, 1, fra);
				std::copy(scores[k].begin(), scores[k].end(), REAL(fra));
			}
		}
	}
	UNPROTECT(1);
	return ans;
}


// ---------------------------------------------------------------------------
// Development check (not used by the estimation): for every evaluation effect
// of every network and behavior variable, compares the contribution that the
// simulation uses with the change of the effect's own actor statistic.
//   network:  calculateContribution(j) for ego i must equal
//             s_i(x with tie i->j) - s_i(x without it);
//             calculateContributions (batched) must equal it bit for bit.
//   behavior: calculateChangeContribution(i, d) must equal
//             s_i(z with z_i + d) - s_i(z), d = -1, +1 within the range.
// The actor statistic need not be s_i (e.g. elementary effects, statistics
// counting each configuration once), so two checks that do not use it:
//   (A) toggle invariance: the contribution of tie i->j is the same with and
//       without that tie (behavior: c(z, +1) == -c(z + 1, -1));
//   (B) path independence: with D(x, j) the signed change of toggling i->j,
//       D(x, j) + D(x^j, k) == D(x, k) + D(x^k, j) for all alters j, k.
//   If (A) or (B) fails, the contributions are not the changes of any
//   function s_i(x), i.e. the effect is not an evaluation effect.
// The state is the observation at the start of PERIOD, changed by NTOGGLE
// random tie toggles per network and random behavior values (R's RNG), so
// that the check does not depend on the observed data only.
// NEGO egos (spread over the actors) are checked, each with all alters.
// Returns a list of vectors with one element per effect.
// ---------------------------------------------------------------------------
namespace
{
const BehaviorLongitudinalData * behaviorDataFor(const Data * pData,
	const BehaviorVariable * pBV)
{
	for (unsigned d = 0; d < pData->rDependentVariableData().size(); d++)
	{
		if (pData->rDependentVariableData()[d]->name() == pBV->name())
		{
			return dynamic_cast<const BehaviorLongitudinalData *>(
				pData->rDependentVariableData()[d]);
		}
	}
	return 0;
}
}

SEXP checkEffectContributions(SEXP DATAPTR, SEXP MODELPTR, SEXP EFFECTSLIST,
	SEXP THETA, SEXP PERIOD, SEXP NEGO, SEXP NTOGGLE)
{
	vector<Data *> * pGroupData = (vector<Data *> *) R_ExternalPtrAddr(DATAPTR);
	Model * pModel = (Model *) R_ExternalPtrAddr(MODELPTR);
	int period = Rf_asInteger(PERIOD);
	int nEgo = Rf_asInteger(NEGO);
	int nToggle = Rf_asInteger(NTOGGLE);
	pModel->needScores(false);
	pModel->needDerivatives(false);
	pModel->needChain(false);
	pModel->needChangeContributions(false);
	updateParameters(EFFECTSLIST, THETA, pGroupData, pModel);
	Data * pData = (*pGroupData)[0];
	EpochSimulation sim(pData, pModel);
	sim.initialize(period);
	Cache * pCache = sim.pCache();

	// random perturbation of the state
	GetRNGstate();
	for (unsigned v = 0; v < sim.rVariables().size(); v++)
	{
		NetworkVariable * pNV =
			dynamic_cast<NetworkVariable *>(sim.rVariables()[v]);
		if (pNV)
		{
			Network * pNet = pNV->pNetwork();
			bool oneMode = pNV->oneModeNetwork();
			for (int t = 0; t < nToggle; t++)
			{
				int i = (int) (unif_rand() * pNet->n());
				int j = (int) (unif_rand() * pNet->m());
				if (oneMode && i == j) continue;
				pNet->setTieValue(i, j, 1 - pNet->tieValue(i, j));
			}
		}
		BehaviorVariable * pBV =
			dynamic_cast<BehaviorVariable *>(sim.rVariables()[v]);
		const BehaviorLongitudinalData * pBD =
			pBV ? behaviorDataFor(pData, pBV) : 0;
		if (pBD && nToggle > 0)
		{
			for (int i = 0; i < pBV->n(); i++)
			{
				if (unif_rand() < 0.3)
				{
					int lo = pBD->min(), hi = pBD->max();
					pBV->value(i, lo + (int) (unif_rand() * (hi - lo + 1)));
				}
			}
		}
	}
	PutRNGstate();

	vector<string> varName, effName, int1, int2;
	vector<double> maxDiff, maxBatchDiff, maxAbsContr, worstContr, worstStat;
	vector<double> maxToggleDiff, maxPathDiff;
	vector<int> nChecked, worstEgo, worstAlter, hasActorStat;

	for (unsigned v = 0; v < sim.rVariables().size(); v++)
	{
		DependentVariable * pVar = sim.rVariables()[v];
		const vector<Effect *> & rEffects =
			pVar->pEvaluationFunction()->rEffects();
		NetworkVariable * pNV = dynamic_cast<NetworkVariable *>(pVar);
		BehaviorVariable * pBV = dynamic_cast<BehaviorVariable *>(pVar);
		if (!pNV && !pBV) continue;
		const BehaviorLongitudinalData * pBD =
			pBV ? behaviorDataFor(pData, pBV) : 0;
		for (unsigned e = 0; e < rEffects.size(); e++)
		{
			const EffectInfo * pInfo = rEffects[e]->pEffectInfo();
			double mDiff = 0, mBatch = 0, mAbs = 0, wC = 0, wS = 0;
			double mToggle = 0, mPath = 0;
			int nC = 0, wE = -1, wA = -1, actorStat = 1;
			if (pNV)
			{
				NetworkEffect * pEffect = (NetworkEffect *) rEffects[e];
				Network * pNet = pNV->pNetwork();
				int n = pNet->n(), m = pNet->m();
				bool oneMode = pNV->oneModeNetwork();
				int egos = min(nEgo, n);
				vector<int> alters;
				vector<double> batch(m + 1);
				for (int egoIndex = 0; egoIndex < egos; egoIndex++)
				{
					int ego = (int) (((long) egoIndex * n) / egos);
					alters.clear();
					for (int j = 0; j < m; j++)
					{
						if (!oneMode || j != ego) alters.push_back(j);
					}
					pair<double, double *> cur =
						pEffect->evaluationStatistic(true);
					if (cur.second == 0) { actorStat = 0; break; }
					double sCur = cur.second[ego];
					delete[] cur.second;
					pCache->initialize(ego);
					pEffect->preprocessEgo(ego);
					pEffect->calculateContributions(alters.data(),
						(int) alters.size(), batch.data());
					for (unsigned a = 0; a < alters.size(); a++)
					{
						int alter = alters[a];
						pCache->initialize(ego);
						pEffect->preprocessEgo(ego);
						double c = pEffect->calculateContribution(alter);
						double bd = fabs(batch[a] - c);
						if (bd > mBatch || std::isnan(bd)) mBatch = bd;
						int tie = pNet->tieValue(ego, alter);
						pNet->setTieValue(ego, alter, 1 - tie);
						pair<double, double *> tog =
							pEffect->evaluationStatistic(true);
						double sTog = tog.second[ego];
						delete[] tog.second;
						pNet->setTieValue(ego, alter, tie);
						double change = tie ? sCur - sTog : sTog - sCur;
						double d = fabs(c - change);
						if (d > mDiff || std::isnan(d))
						{
							mDiff = d; wE = ego; wA = alter; wC = c; wS = change;
						}
						if (fabs(c) > mAbs) mAbs = fabs(c);
						nC++;
					}
					// (A) and (B): D0[a] = signed change of toggling alters[a];
					// M[a][k] = the same for alters[k] after toggling alters[a]
					int na = alters.size();
					vector<double> D0(na);
					for (int a = 0; a < na; a++)
					{
						D0[a] = pNet->tieValue(ego, alters[a]) ? -batch[a] : batch[a];
					}
					vector<double> M((size_t) na * na);
					vector<double> b2(m + 1);
					for (int a = 0; a < na; a++)
					{
						int alter = alters[a];
						int tie = pNet->tieValue(ego, alter);
						pNet->setTieValue(ego, alter, 1 - tie);
						pCache->initialize(ego);
						pEffect->preprocessEgo(ego);
						pEffect->calculateContributions(alters.data(), na,
							b2.data());
						for (int k = 0; k < na; k++)
						{
							M[(size_t) a * na + k] =
								pNet->tieValue(ego, alters[k]) ? -b2[k] : b2[k];
						}
						pNet->setTieValue(ego, alter, tie);
					}
					for (int a = 0; a < na; a++)
					{
						double dt = fabs(M[(size_t) a * na + a] + D0[a]);
						if (dt > mToggle || std::isnan(dt)) mToggle = dt;
						for (int k = a + 1; k < na; k++)
						{
							double dp = fabs(D0[a] + M[(size_t) a * na + k] -
								D0[k] - M[(size_t) k * na + a]);
							if (dp > mPath || std::isnan(dp)) mPath = dp;
						}
					}
				}
			}
			else
			{
				BehaviorEffect * pEffect = (BehaviorEffect *) rEffects[e];
				int n = pBV->n();
				int egos = min(nEgo, n);
				vector<double> currentValues(n);
				for (int k = 0; k < egos; k++)
				{
					int ego = (int) (((long) k * n) / egos);
					for (int i = 0; i < n; i++)
					{
						currentValues[i] = pBV->centeredValue(i);
					}
					pair<double, double *> cur =
						pEffect->evaluationStatistic(currentValues.data(), true);
					if (cur.second == 0) { actorStat = 0; break; }
					double sCur = cur.second[ego];
					delete[] cur.second;
					int z = pBV->value(ego);
					for (int dlt = -1; dlt <= 1; dlt += 2)
					{
						if (pBD && (z + dlt < pBD->min() || z + dlt > pBD->max()))
						{
							continue;
						}
						pCache->initialize(ego);
						pEffect->preprocessEgo(ego);
						double c = pEffect->calculateChangeContribution(ego, dlt);
						pBV->value(ego, z + dlt);
						currentValues[ego] = pBV->centeredValue(ego);
						pair<double, double *> nw =
							pEffect->evaluationStatistic(currentValues.data(), true);
						double sNew = nw.second[ego];
						delete[] nw.second;
						pBV->value(ego, z);
						currentValues[ego] = pBV->centeredValue(ego);
						double change = sNew - sCur;
						double d = fabs(c - change);
						if (d > mDiff || std::isnan(d))
						{
							mDiff = d; wE = ego; wA = dlt; wC = c; wS = change;
						}
						if (fabs(c) > mAbs) mAbs = fabs(c);
						nC++;
						if (dlt == 1)
						{
							// (A): c(z, +1) == -c(z + 1, -1)
							pBV->value(ego, z + 1);
							pCache->initialize(ego);
							pEffect->preprocessEgo(ego);
							double cBack = pEffect->calculateChangeContribution(ego, -1);
							pBV->value(ego, z);
							double dt = fabs(c + cBack);
							if (dt > mToggle || std::isnan(dt)) mToggle = dt;
						}
					}
				}
			}
			varName.push_back(pVar->name());
			effName.push_back(pInfo->effectName());
			int1.push_back(pInfo->interactionName1());
			int2.push_back(pInfo->interactionName2());
			maxDiff.push_back(mDiff);
			maxBatchDiff.push_back(mBatch);
			maxAbsContr.push_back(mAbs);
			worstContr.push_back(wC);
			worstStat.push_back(wS);
			maxToggleDiff.push_back(mToggle);
			maxPathDiff.push_back(mPath);
			nChecked.push_back(nC);
			worstEgo.push_back(wE);
			worstAlter.push_back(wA);
			hasActorStat.push_back(actorStat);
		}
	}

	int ne = varName.size();
	SEXP ans = PROTECT(Rf_allocVector(VECSXP, 15));
	SEXP nms = PROTECT(Rf_allocVector(STRSXP, 15));
	const char * names[] = {"variable", "effect", "interaction1",
		"interaction2", "maxDiff", "maxBatchDiff", "maxAbsContribution",
		"worstContribution", "worstStatChange", "nChecked", "worstEgo",
		"worstAlterOrDelta", "actorStatistics", "maxToggleDiff", "maxPathDiff"};
	vector<string> * strs[] = {&varName, &effName, &int1, &int2};
	for (int k = 0; k < 4; k++)
	{
		SEXP s = PROTECT(Rf_allocVector(STRSXP, ne));
		for (int i = 0; i < ne; i++)
		{
			SET_STRING_ELT(s, i, Rf_mkChar((*strs[k])[i].c_str()));
		}
		SET_VECTOR_ELT(ans, k, s);
		UNPROTECT(1);
	}
	vector<double> * dbls[] = {&maxDiff, &maxBatchDiff, &maxAbsContr,
		&worstContr, &worstStat};
	for (int k = 0; k < 5; k++)
	{
		SEXP s = PROTECT(Rf_allocVector(REALSXP, ne));
		for (int i = 0; i < ne; i++) REAL(s)[i] = (*dbls[k])[i];
		SET_VECTOR_ELT(ans, 4 + k, s);
		UNPROTECT(1);
	}
	vector<int> * ints[] = {&nChecked, &worstEgo, &worstAlter, &hasActorStat};
	for (int k = 0; k < 4; k++)
	{
		SEXP s = PROTECT(Rf_allocVector(INTSXP, ne));
		for (int i = 0; i < ne; i++) INTEGER(s)[i] = (*ints[k])[i];
		SET_VECTOR_ELT(ans, 9 + k, s);
		UNPROTECT(1);
	}
	for (int k = 0; k < 15; k++)
	{
		SET_STRING_ELT(nms, k, Rf_mkChar(names[k]));
	}
	vector<double> * extra[] = {&maxToggleDiff, &maxPathDiff};
	for (int k = 0; k < 2; k++)
	{
		SEXP s = PROTECT(Rf_allocVector(REALSXP, ne));
		for (int i = 0; i < ne; i++) REAL(s)[i] = (*extra[k])[i];
		SET_VECTOR_ELT(ans, 13 + k, s);
		UNPROTECT(1);
	}
	Rf_setAttrib(ans, R_NamesSymbol, nms);
	UNPROTECT(2);
	return ans;
}

}
