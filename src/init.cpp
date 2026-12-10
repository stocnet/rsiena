
#include <stdlib.h> // for NULL
#include <cstdio>
#include <exception>
#include "siena07setup.h"
#include "siena07models.h"
#include "utils/Utils.h"

// R stuff last redefine length macro
#include <R.h>
//#include <Rinternals.h> // included by siena07models.h
#include <R_ext/Rdynload.h>

/*
  Exception-safe entry points.

  Every routine that R can .Call is registered through SafeCall<&f>::call
  instead of &f.  SafeCall catches any C++ exception thrown inside f,
  copies its message into a local buffer, lets the exception object (and
  all C++ objects on the unwound stack) be destroyed, and only then hands
  the message to Rf_error.  Previously the package relied on
  std::set_terminate(Rterminate), which called Rf_error from inside the
  terminate handler: undefined behaviour, installed only after setupData,
  and blind to exceptions not derived from std::exception.
*/
namespace
{
template <auto F> struct SafeCall;

template <typename... Args, SEXP (*F)(Args...)>
struct SafeCall<F>
{
	static SEXP call(Args... args)
	{
		char message[2048];
		try
		{
			return F(args...);
		}
		catch (const std::exception & e)
		{
			std::snprintf(message, sizeof(message), "%s", e.what());
		}
		catch (...)
		{
			std::snprintf(message, sizeof(message), "unknown C++ exception");
		}
		// The exception has been fully handled here; no C++ destructors are
		// skipped by the longjmp in Rf_error.
		Rf_error("%s (exception in RSiena C++ code)", message);
		return R_NilValue; // not reached
	}
};
}

extern "C"
{

/*
  From tools::package_native_routine_registration_skeleton.

  And I looked at how it is done in base package methods.
*/

// The cast through void (*)(void), the generic function pointer type, keeps
// the pointer as it is and avoids -Wcast-function-type.
#define CALLDEF(name, n)  {#name, \
	(DL_FUNC) (void (*)(void)) &SafeCall<&name>::call, n}

static const R_CallMethodDef CallEntries[] = {
   CALLDEF(bayesChainSteps, 8),
   CALLDEF(bayesLoglik, 8),
   CALLDEF(bayesCopyChains, 4),
   CALLDEF(Behavior, 2),
   CALLDEF(Continuous, 2),
   CALLDEF(Bipartite, 2),
   CALLDEF(ChangingCovariates, 2),
   CALLDEF(ChangingDyadicCovariates, 2),
   CALLDEF(clearStoredChains, 3),
   CALLDEF(checkEffectContributions, 7),
   CALLDEF(ConstantCovariates, 2),
   CALLDEF(Constraints, 7),
   CALLDEF(deleteData, 1),
   CALLDEF(deleteModel, 1),
   CALLDEF(DyadicCovariates, 2),
   CALLDEF(effects, 2),
   CALLDEF(ExogEvent, 2),
   CALLDEF(forwardModel, 17),
   CALLDEF(forwardModelThreaded, 16),
   CALLDEF(getChainProbabilities, 8),
   CALLDEF(chainLoglikThreaded, 8),
   CALLDEF(getTargets, 6),
   CALLDEF(interactionEffects, 2),
   CALLDEF(mlInitializeSubProcesses, 10),
   CALLDEF(mlMakeChains, 9),
   CALLDEF(mlPeriod, 13),
   CALLDEF(mlChainsThreaded, 18),
   CALLDEF(OneMode, 2),
   CALLDEF(setupData, 2),
   CALLDEF(setupModelOptions, 12),
    {NULL, NULL, 0}
};

void R_init_RSiena(DllInfo *dll)
{
    siena::setRThread();
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}

}
