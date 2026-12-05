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
void runMLSteps(MLSimulation * pSimulation, int period, int nrunMH,
	bool scores, bool derivatives)
{
	pSimulation->overrideModelFlags(false, false);
	pSimulation->numberMLSteps(nrunMH);
	pSimulation->runEpoch(period);
	pSimulation->overrideModelFlags(scores, derivatives);
	pSimulation->updateProbabilities(pSimulation->pChain(),
		pSimulation->pChain()->pFirst()->pNext(),
		pSimulation->pChain()->pLast()->pPrevious());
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
 * This is forwardModel without its options for finite differences, stored
 * seeds, chains, likelihoods, actor statistics and change contributions,
 * which R must not ask for here. With RETURNDEPS the simulated dependent
 * variables are returned as by forwardModel: the worker threads copy them into
 * plain C++ vectors and the R objects are made on this thread afterwards.
 *
 * Every (simulation, group, period) is one task with its own random stream
 * (ThreadRandomStream), seeded by a 64-bit number drawn from R's generator
 * before any thread starts. So the results depend on the R seed only, not on
 * the number of threads or on which thread runs which task; they differ from
 * those of forwardModel (other random numbers), within Monte Carlo error.
 *
 * Returns a list of NSIMS elements, each list(fra, scores, ntim, sims) with
 * fra and scores (NULL if !DERIV) dim x totalPeriods matrices as in
 * forwardModel, and sims (NULL if !RETURNDEPS) as element 6 of its result.
 */
SEXP forwardModelThreaded(SEXP NSIMS, SEXP THREADS, SEXP DERIV,
	SEXP DATAPTR, SEXP MODELPTR, SEXP EFFECTSLIST, SEXP THETA,
	SEXP RETURNDEPS)
{
	vector<Data *> * pGroupData = (vector<Data *> *) R_ExternalPtrAddr(DATAPTR);
	Model * pModel = (Model *) R_ExternalPtrAddr(MODELPTR);
	int nGroups = pGroupData->size();
	int totObservations = totalPeriods(*pGroupData);
	int nsims = Rf_asInteger(NSIMS);
	int nThreads = Rf_asInteger(THREADS);
	int deriv = Rf_asInteger(DERIV);
	bool returnDeps = Rf_asLogical(RETURNDEPS) == TRUE;
	if (nsims < 1 || nsims == NA_INTEGER)
	{
		throw std::invalid_argument("forwardModelThreaded: nsims < 1");
	}
	if (nThreads < 1 || nThreads == NA_INTEGER)
	{
		nThreads = 1;
	}

	/* model flags as in forwardModel without chains */
	pModel->needScores(deriv);
	pModel->needDerivatives(false);
	pModel->needChain(false);
	pModel->needChangeContributions(false);
	updateParameters(EFFECTSLIST, THETA, pGroupData, pModel);
	bool conditional = pModel->conditional();

	vector<StatisticSpec> specs;
	parseStatisticSpecs(EFFECTSLIST, &specs);
	int dim = specs.size();

	/* the tasks, with seeds from R's generator (on this thread) */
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
		int column = 0;
		for (int group = 0; group < nGroups; group++)
		{
			int observations = (*pGroupData)[group]->observationCount();
			for (int period = 0; period < observations - 1; period++)
			{
				Task task = {sim, group, period, column++, drawTaskSeed()};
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
	for (int sim = 0; sim < nsims; sim++)
	{
		SEXP one = Rf_allocVector(VECSXP, 4);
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
	}

	/* simulated dependent variables per task, if asked for */
	vector<vector<SimulatedValues> > taskValues(returnDeps ? tasks.size() : 0);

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
			Data * pData = (*pGroupData)[task.group];
			std::unique_ptr<EpochSimulation> & pSim = simulations[task.group];
			if (!pSim)
			{
				pSim.reset(new EpochSimulation(pData, pModel));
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
			if (conditional)
			{
				rntim[task.sim][task.column] = pSim->time();
			}
			if (returnDeps)
			{
				copySimulatedValues(pSim.get(), &taskValues[k]);
			}
		};
	});
	if (workers.failed())
	{
		UNPROTECT(1);
		workers.rethrowFirst();
	}
	if (returnDeps)
	{
		/* sims[[group]][[variable]][[period]] as in forwardModel */
		int nVariables = (*pGroupData)[0]->rDependentVariableData().size();
		for (int sim = 0; sim < nsims; sim++)
		{
			SET_VECTOR_ELT(VECTOR_ELT(ans, sim), 3, allocateSims(*pGroupData));
		}
		for (size_t k = 0; k < tasks.size(); k++)
		{
			const Task & task = tasks[k];
			SEXP groupSims = VECTOR_ELT(VECTOR_ELT(VECTOR_ELT(ans, task.sim), 3),
				task.group);
			for (unsigned i = 0; i < taskValues[k].size() &&
				(int) i < nVariables; i++)
			{
				SET_VECTOR_ELT(VECTOR_ELT(groupSims, i), task.period,
					simulatedValuesToSexp(taskValues[k][i]));
			}
			vector<SimulatedValues>().swap(taskValues[k]);
		}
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
	SEXP RETURNLOGLIK, SEXP ONLYLOGLIK)
{
	/* do some MH steps and return some or all of the scores and derivs
	   of the chain at the end or the calculated log likelihood*/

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
	int onlyLoglik = 0;
	if (!Rf_isNull(ONLYLOGLIK))
	{
		onlyLoglik = Rf_asInteger(ONLYLOGLIK);
	}

	// get the value from .Random.seed into memory
	GetRNGstate();

	/* nrunMH MH steps, then the scores and derivatives of the chain; the
	   flags are also left on the model, as before */
	int nrunMH = Rf_asInteger(NRUNMH);
	pModel->numberMLSteps(nrunMH);
	pModel->needScores(!onlyLoglik);
	pModel->needDerivatives(deriv);
	runMLSteps(pMLSimulation.get(), period, nrunMH, !onlyLoglik, deriv);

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
		const vector<DependentVariable *> rVariables = pMLSimulation->rVariables();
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

	if (!onlyLoglik)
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
	else
	{
		PROTECT(ans = Rf_allocVector(VECSXP, 5));
		nProtects++;
		SET_VECTOR_ELT(ans, 0, Rf_ScalarReal(loglik));
		SET_VECTOR_ELT(ans, 1, accepts);
		SET_VECTOR_ELT(ans, 2, rejects);
		SET_VECTOR_ELT(ans, 3, aborts);
//		SET_VECTOR_ELT(ans, 4, sims);
//		SET_VECTOR_ELT(ans, 5, theseDeps);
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
 * next state), without chains, likelihoods or a chain store kept by the
 * caller.
 *
 * With INIT the NCHAINS chains of a period are copies of the last stored one,
 * which is removed; otherwise they are the last NCHAINS stored ones (left
 * there by the previous call). At the end the NCHAINS chains are stored.
 *
 * Every (period, chain) is one task, with its own random stream seeded from
 * R's generator before any thread starts, so the results depend on the R
 * seed, NCHAINS and the iterations per call, not on the number of threads.
 *
 * Returns list(fra, derivs, accepts, rejects, aborts, sims), each a list of
 * NSIMS elements; fra[[b]] is a dim x rows matrix, derivs[[b]] (NULL if
 * !DERIV) a list of rows derivative vectors as from mlPeriod, accepts[[b]]
 * etc. lists of rows matrices as from mlPeriod, sims[[b]] (NULL if
 * !RETURNDEPS) a list of rows lists of simulated variables.
 */
SEXP mlChainsThreaded(SEXP DERIV, SEXP DATAPTR, SEXP MODELPTR,
	SEXP EFFECTSLIST, SEXP THETA, SEXP CALLGRID, SEXP NRUNMH, SEXP NSIMS,
	SEXP NCHAINS, SEXP THREADS, SEXP INIT, SEXP RETURNDEPS)
{
	vector<Data *> * pGroupData = (vector<Data *> *) R_ExternalPtrAddr(DATAPTR);
	Model * pModel = (Model *) R_ExternalPtrAddr(MODELPTR);
	int deriv = Rf_asInteger(DERIV);
	int nsims = Rf_asInteger(NSIMS);
	int nChains = Rf_asInteger(NCHAINS);
	int nThreads = Rf_asInteger(THREADS);
	bool init = Rf_asLogical(INIT) == TRUE;
	bool returnDeps = Rf_asLogical(RETURNDEPS) == TRUE;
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
		if (init)
		{
			if (store.empty())
			{
				throw std::logic_error("mlChainsThreaded: no stored chain");
			}
			for (int k = 0; k < nChains; k++)
			{
				row.chains.push_back(store.back()->copyChain());
			}
			pModel->deleteLastChainStore(row.groupPeriod);
		}
		else
		{
			if ((int) store.size() < nChains)
			{
				throw std::logic_error("mlChainsThreaded: too few stored chains");
			}
			row.chains.assign(store.end() - nChains, store.end());
			store.erase(store.end() - nChains, store.end());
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
		for (int k = 0; k < nChains && k < nsims; k++)
		{
			Task task = {r, k, drawTaskSeed(), rows[r].permutationLength};
			tasks.push_back(task);
		}
	}
	PutRNGstate();

	// results per (iteration, row)
	size_t nResults = (size_t) nsims * nRows;
	vector<vector<double> > scores(nResults);
	vector<vector<double> > derivatives(deriv ? nResults : 0);
	vector<vector<int> > accepts(nResults), rejects(nResults);
	vector<vector<int> > aborts(nResults);
	vector<vector<SimulatedValues> > values(returnDeps ? nResults : 0);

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
			for (int b = task.chain; b < nsims; b += nChains)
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
				finishMLChain(pSim.get());
				delete pCurrent;
				pCurrent = pSim->pChain()->copyChain();
				task.permutationLength = pSim->currentPermutationLength();

				size_t res = (size_t) b * nRows + task.row;
				int nv = pSim->rVariables().size();
				accepts[res].assign(nv * NBRTYPES, 0);
				rejects[res].assign(nv * NBRTYPES, 0);
				aborts[res].assign(NBRTYPES, 0);
				copyMLCounts(pSim.get(), accepts[res].data(),
					rejects[res].data(), aborts[res].data());
				if (returnDeps)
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
			}
		};
	});

	// store the chains (also after an error, so the model stays usable) and
	// the mean of the adapted permutation lengths
	for (int r = 0; r < nRows; r++)
	{
		for (int k = 0; k < nChains; k++)
		{
			pModel->chainStore(*rows[r].chains[k], rows[r].groupPeriod);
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
	SEXP ans = PROTECT(Rf_allocVector(VECSXP, 6));
	SEXP fras = PROTECT(Rf_allocVector(VECSXP, nsims));
	SEXP dffs = PROTECT(Rf_allocVector(VECSXP, nsims));
	SEXP accs = PROTECT(Rf_allocVector(VECSXP, nsims));
	SEXP rejs = PROTECT(Rf_allocVector(VECSXP, nsims));
	SEXP abts = PROTECT(Rf_allocVector(VECSXP, nsims));
	SEXP simss = PROTECT(Rf_allocVector(VECSXP, nsims));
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
		for (int r = 0; r < nRows; r++)
		{
			size_t res = (size_t) b * nRows + r;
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
		}
	}
	SET_VECTOR_ELT(ans, 0, fras);
	SET_VECTOR_ELT(ans, 1, dffs);
	SET_VECTOR_ELT(ans, 2, accs);
	SET_VECTOR_ELT(ans, 3, rejs);
	SET_VECTOR_ELT(ans, 4, abts);
	SET_VECTOR_ELT(ans, 5, simss);
	UNPROTECT(7);
	return ans;
}

// ----------------------------------------------------------------------------
// Bayesian estimation (multi_siena): all rows (group, period) in one call
// ----------------------------------------------------------------------------

/**
 * MH steps for the Bayesian estimation (multi_siena): NRUNMH[row] steps on
 * the last stored chain of every row (group, period) of CALLGRID, with the
 * parameters THETAMAT[group, ]. This is what mlPeriod does with onlyLoglik
 * for each row in turn (no scores, derivatives or likelihood, which
 * multi_siena does not use); the chain that results replaces the stored one.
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
	// the flags mlPeriod leaves on the model with onlyLoglik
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
 * Returns a vector with one value per row.
 */
SEXP bayesLoglik(SEXP DATAPTR, SEXP MODELPTR, SEXP EFFECTSLIST,
	SEXP THETAMAT, SEXP CALLGRID, SEXP THREADS, SEXP MEMBER)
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
	// as getChainProbabilities
	pModel->needScores(false);
	pModel->needDerivatives(false);
	pModel->numberMLSteps(0);

	SEXP ans = PROTECT(Rf_allocVector(REALSXP, nRows));
	double * loglik = REAL(ans);
	auto run = [&](size_t r)
	{
		rows[r].pSim->runEpoch(rows[r].period);
		loglik[r] = rows[r].pSim->calculateLikelihood();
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
	UNPROTECT(1);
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
	int index = pModel->rChainStore(groupPeriod).size() - Rf_asInteger(INDEX);
	if (index < 0)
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
				for (int k = 0; k < egos; k++)
				{
					int ego = (int) (((long) k * n) / egos);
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
