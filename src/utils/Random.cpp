/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * Web: http://www.stats.ox.ac.uk/~snijders/siena/
 *
 * File: Random.cpp
 *
 * Description: This file contains the implementation of random number
 * generation utilities.
 *****************************************************************************/

#include "Random.h"
#include <sys/time.h>
#include <Rmath.h>
#include <vector>
#undef length
#include <Rinternals.h>

#include <cmath>
#include <random>
#include <atomic>

namespace siena
{

// ----------------------------------------------------------------------------
// Section: Thread-local streams
// ----------------------------------------------------------------------------

// The stream installed on this thread, or null: use R's generator.
static thread_local ThreadRandomStream * tlpStream = 0;

// The number of streams installed on all threads. With MinGW a
// thread_local is looked up through emulated TLS (__emutls_get_address,
// pthread_getspecific) on every access; when no stream is installed at all
// (serial runs) that lookup is skipped.
static std::atomic<int> gInstalledStreams(0);

static inline ThreadRandomStream * currentStream()
{
	return gInstalledStreams.load(std::memory_order_relaxed) ? tlpStream : 0;
}

static std::uint64_t splitmix64(std::uint64_t & x)
{
	std::uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
	z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
	z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
	return z ^ (z >> 31);
}

static inline std::uint64_t rotl(std::uint64_t x, int k)
{
	return (x << k) | (x >> (64 - k));
}

ThreadRandomStream::ThreadRandomStream(std::uint64_t seed)
{
	this->reseed(seed);
	this->lpPrevious = tlpStream;
	tlpStream = this;
	gInstalledStreams++;
}

ThreadRandomStream::~ThreadRandomStream()
{
	tlpStream = this->lpPrevious;
	gInstalledStreams--;
}

void ThreadRandomStream::reseed(std::uint64_t seed)
{
	std::uint64_t x = seed;
	for (int i = 0; i < 4; i++)
	{
		this->ls[i] = splitmix64(x);
	}
}

/** xoshiro256++ (Blackman and Vigna). */
std::uint64_t ThreadRandomStream::next()
{
	std::uint64_t * s = this->ls;
	const std::uint64_t result = rotl(s[0] + s[3], 23) + s[0];
	const std::uint64_t t = s[1] << 17;
	s[2] ^= s[0];
	s[3] ^= s[1];
	s[1] ^= s[2];
	s[0] ^= s[3];
	s[2] ^= t;
	s[3] = rotl(s[3], 45);
	return result;
}

double ThreadRandomStream::nextUniform()
{
	// 53 random bits, shifted by half a unit: strictly inside (0,1).
	return ((this->next() >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}

namespace
{
// Adapter so that the standard distributions can draw from a stream.
struct StreamBits
{
	typedef std::uint64_t result_type;
	ThreadRandomStream * p;
	static constexpr result_type min() { return 0; }
	static constexpr result_type max() { return ~result_type(0); }
	result_type operator()() { return p->next(); }
};
}

// ----------------------------------------------------------------------------
// Section: Methods for drawing random numbers
// ----------------------------------------------------------------------------

/**
 * Draws a uniformly distributed random double from the interval (0,1).
 */
double nextDouble()
{
	ThreadRandomStream * pStream = currentStream();
	if (pStream)
	{
		return pStream->nextUniform();
	}
    return unif_rand();
}


/**
 * Returns an exponential variate for the given rate parameter.
 * QAD for comparison with Delphi or for SienaProfile.exe
 */
double nextExponentialQAD(double lambda)
{
    return - log(nextDouble()) / lambda;
}


/**
 * Returns an exponential variate for the given rate parameter.
 * More sophisticated method from R for ongoing use.
 */
double nextExponential(double lambda)
{
	ThreadRandomStream * pStream = currentStream();
	if (pStream)
	{
		return -std::log(pStream->nextUniform()) / lambda;
	}
	return rexp(1/lambda);
}

/**
 * Returns a gamma variate for the given shape and scale parameters.
 */

double nextGamma(double shape, double scale)
{
	ThreadRandomStream * pStream = currentStream();
	if (pStream)
	{
		StreamBits bits = {pStream};
		return std::gamma_distribution<double>(shape, scale)(bits);
	}
	return rgamma(shape, scale);
}

/**
 * Returns a normal variate for the given mean and standard deviation
 * parameters.
 */

double nextNormal(double mean, double standardDeviation)
{
	ThreadRandomStream * pStream = currentStream();
	if (pStream)
	{
		StreamBits bits = {pStream};
		return std::normal_distribution<double>(mean,
			standardDeviation)(bits);
	}
	return rnorm(mean, standardDeviation);
}

/**
 * Returns the normal density for the given value, mean and standard deviation
 * parameters. The log will be returned if log is TRUE.
 */

double normalDensity(double value, double mean, double standardDeviation,
	 int log)
{
	return dnorm(value, mean, standardDeviation, log);
}
/**
 * Draws a uniformly distributed random integer from the interval [0,n).
 */
int nextInt(int n)
{
    return (int) (n * nextDouble());
}


/**
 * Draws a random integer from the interval [0,n) such that each value <i>i</i>
 * has the probability <i>p</i>[<i>i</i>] of occurrence. The probability vector
 * <i>p</i> should sum up to 1.
 */
int nextIntWithProbabilities(int n, const double * p)
{
    // Draw a uniform random number 'value' from (0,1) and iteratively
    // find the first i such that p[0] + p[1] + ... + p[i] >= value.

    double value = nextDouble();
    int i = 0;
    double sum = p[0];

    while (sum < value && i < n - 1)
    {
        i++;
        sum += p[i];
    }

    // Because of rounding errors, the sum of all probabilities might still
    // be lower than the random value. In this case return the last element
    // with a positive probability of occurrence.

    if (i == n - 1)
    {
        while (p[i] == 0 && i > 0)
        {
            i--;
        }
    }

    return i;
}


// Temporarily commented out as we don't have the Random class anymore.

///**
// * Stores the current state of the R random number seed
// * \return None
// */
//void Random::storeState()
//{
//    SEXP rs;
//    PROTECT(rs = install(".Random.seed"));
//    PutRNGstate();
//    SEXP ans;
//    PROTECT(ans = findVar(rs, R_GlobalEnv));
//    this->state = new std::vector<int>(Rf_length(ans));
//    /* copy ans to this->state */
//    int *start = INTEGER(ans);
//    for (int i = 0; i < Rf_length(ans); i++)
//    {
//        (*(this->state))[i] = *start++;
//    }
//    UNPROTECT(2);
//    return;
//}
//
//
///**
// * Restores the current state of the R random number seed from the value of the
// * state
// * \return None
// */
//void Random::restoreState()
//{
//    SEXP rs;
//    PROTECT(rs = install(".Random.seed"));
//    SEXP ans;
//    PROTECT(ans = allocVector(INTSXP, this->state->size()));
//    /* copy this->state to ans */
//    int *start = INTEGER(ans);
//    for (int i = 0; i < Rf_length(ans); i++)
//    {
//        *start++ = (*(this->state))[i];
//    }
//    /* set rs to be ans */
//    defineVar(rs, ans, R_GlobalEnv);
//    GetRNGstate();
//    UNPROTECT(2);
//    return;
//}

}
