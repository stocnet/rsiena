/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * File: FastMath.h
 *
 * Description: A fast exp for the simulation hot paths.
 *
 * The Windows (UCRT) std::exp costs about 27 ns per call. fastExp costs
 * about 4.4 ns (measured with g++ -O2, Rtools45), and its maximum relative
 * error on [-700, 0] is 3e-16 (1-2 ulp). It is not bit-identical to
 * std::exp. Results agree to the last bits except where a random decision
 * falls exactly on a probability boundary.
 *
 * Algorithm (Cephes exp): x = k ln2 + r with |r| <= ln2 / 2 (ln2 split into
 * two parts for an exact reduction), exp(r) = 1 + 2 P(r^2) r / (Q(r^2) -
 * P(r^2) r), then scaling by 2^k through the exponent bits. Arguments
 * outside (-708, 709), including NaN and +-Inf, are passed to std::exp.
 *****************************************************************************/

#ifndef FASTMATH_H_
#define FASTMATH_H_

#include <cmath>
#include <cstdint>
#include <cstring>

namespace siena
{

inline double fastExp(double x)
{
	if (!(x > -708.0 && x < 709.0))
	{
		return std::exp(x);
	}
	const double LOG2E = 1.4426950408889634073599;
	const double C1 = 6.93145751953125E-1;
	const double C2 = 1.42860682030941723212E-6;
	double k = std::floor(LOG2E * x + 0.5);
	double r = x - k * C1;
	r -= k * C2;
	double rr = r * r;
	double p = r * ((1.26177193074810590878E-4 * rr +
		3.02994407707441961300E-2) * rr + 9.99999999999999999910E-1);
	double q = ((3.00198505138664455042E-6 * rr +
		2.52448340349684104192E-3) * rr + 2.27265548208155028766E-1) * rr +
		2.00000000000000000009E0;
	double e = 1.0 + 2.0 * (p / (q - p));
	// multiply by 2^k: add k to the exponent field (no overflow or
	// underflow in the guarded range)
	std::int64_t ki = (std::int64_t) k;
	std::uint64_t bits;
	std::memcpy(&bits, &e, sizeof(bits));
	bits += (std::uint64_t) ki << 52;
	std::memcpy(&e, &bits, sizeof(bits));
	return e;
}

}

#endif /* FASTMATH_H_ */
