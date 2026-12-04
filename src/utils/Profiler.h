/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * File: Profiler.h
 *
 * Description: Optional scoped timers for finding hot spots.
 *
 * Normal builds: SIENA_PROFILE_SCOPE(name) expands to nothing (zero cost).
 *
 * Profiling build: compile with -DSIENA_PROFILE, e.g.
 *   PKG_CPPFLAGS="-DSIENA_PROFILE" R CMD INSTALL .
 * and set the environment variable SIENA_PROFILE_OUT to a file name before
 * loading RSiena. When the DLL is unloaded (end of the R session) a table
 * of call counts and inclusive times per scope is written to that file.
 * Times are inclusive (nested scopes are counted in their parents too).
 *****************************************************************************/

#ifndef PROFILER_H_
#define PROFILER_H_

#ifdef SIENA_PROFILE

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>

namespace siena
{
namespace profiler
{
struct Entry
{
	long long calls = 0;
	double seconds = 0;
};

struct Registry
{
	std::map<std::string, Entry> entries;

	~Registry()
	{
		const char * path = std::getenv("SIENA_PROFILE_OUT");
		if (!path || entries.empty())
		{
			return;
		}
		FILE * f = std::fopen(path, "a");
		if (!f)
		{
			return;
		}
		std::fprintf(f, "%-45s %14s %12s %12s\n", "scope", "calls",
			"seconds", "us/call");
		for (const auto & e : entries)
		{
			std::fprintf(f, "%-45s %14lld %12.4f %12.4f\n", e.first.c_str(),
				e.second.calls, e.second.seconds,
				1e6 * e.second.seconds / (e.second.calls ? e.second.calls : 1));
		}
		std::fprintf(f, "\n");
		std::fclose(f);
	}
};

inline Registry registry;

class Scope
{
public:
	explicit Scope(Entry & entry) :
		lentry(entry), lstart(std::chrono::steady_clock::now())
	{
	}
	~Scope()
	{
		lentry.calls++;
		lentry.seconds += std::chrono::duration<double>(
			std::chrono::steady_clock::now() - lstart).count();
	}
private:
	Entry & lentry;
	std::chrono::steady_clock::time_point lstart;
};
}
}

#define SIENA_PROFILE_CONCAT2(a, b) a##b
#define SIENA_PROFILE_CONCAT(a, b) SIENA_PROFILE_CONCAT2(a, b)
#define SIENA_PROFILE_SCOPE(name) \
	static siena::profiler::Entry & SIENA_PROFILE_CONCAT(sienaProfEntry, \
		__LINE__) = siena::profiler::registry.entries[name]; \
	siena::profiler::Scope SIENA_PROFILE_CONCAT(sienaProfScope, __LINE__)( \
		SIENA_PROFILE_CONCAT(sienaProfEntry, __LINE__))

// Scope whose name is computed at run time (one map lookup per use: only for
// coarse-grained places, e.g. one batch of one effect).
#define SIENA_PROFILE_DYNAMIC_SCOPE(nameExpr) \
	siena::profiler::Scope SIENA_PROFILE_CONCAT(sienaProfScope, __LINE__)( \
		siena::profiler::registry.entries[nameExpr])

#else

#define SIENA_PROFILE_SCOPE(name)
#define SIENA_PROFILE_DYNAMIC_SCOPE(nameExpr)

#endif

#endif /* PROFILER_H_ */
