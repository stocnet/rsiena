/******************************************************************************
 * SIENA: Simulation Investigation for Empirical Network Analysis
 *
 * File: FastMath.h
 *
 * Description: A fast exp and log for the simulation hot paths.
 *
 * The Windows (UCRT) std::exp costs about 27 ns per call, and the MinGW
 * std::log uses the x87 instruction fyl2x. fastExp and fastLog are
 * polynomial versions (Cephes) with a maximum relative error of 1-2 ulp
 * (checked against std::exp and std::log, dev/CHANGES_robert.md 16). They are
 * not bit-identical to std::exp and std::log. Results agree to the last bits
 * except where a random decision falls exactly on a probability boundary.
 *
 * exp (Cephes exp): x = k ln2 + r with |r| <= ln2 / 2 (ln2 split into two
 * parts for an exact reduction), exp(r) = 1 + 2 P(r^2) r / (Q(r^2) -
 * P(r^2) r), then scaling by 2^k through the exponent bits. k is rounded to
 * the nearest integer by adding and subtracting 1.5 * 2^52 (no call to
 * floor, which is a library call without SSE4.1); the low bits of the sum
 * are k itself. Arguments outside (-708, 709), including NaN and +-Inf, are
 * passed to std::exp.
 *
 * fastExpShifted computes exp(v[k] - shift) for an array with GCC / clang
 * vector extensions (two doubles per operation with SSE2, NEON on arm64),
 * with the same operations as fastExp per element, so the values are those
 * of fastExp.
 *
 * log (Cephes log): x = m 2^e with m in [sqrt(1/2), sqrt(2)) from the
 * exponent bits, then a rational approximation in m - 1, or in
 * (m - 1) / (m + 1) for |e| > 2. Arguments that are not positive, normal and
 * finite are passed to std::log.
 *****************************************************************************/

#ifndef FASTMATH_H_
#define FASTMATH_H_

#include <cmath>
#include <cstdint>
#include <cstring>
#include <cfloat>

namespace siena
{

namespace fastmath
{
const double LOG2E = 1.4426950408889634073599;
const double C1 = 6.93145751953125E-1;
const double C2 = 1.42860682030941723212E-6;
// 1.5 * 2^52: x + ROUND - ROUND rounds x to the nearest integer
const double ROUND = 6755399441055744.0;
const double P0 = 1.26177193074810590878E-4;
const double P1 = 3.02994407707441961300E-2;
const double P2 = 9.99999999999999999910E-1;
const double Q0 = 3.00198505138664455042E-6;
const double Q1 = 2.52448340349684104192E-3;
const double Q2 = 2.27265548208155028766E-1;
const double Q3 = 2.00000000000000000009E0;

inline std::int64_t bitsOf(double x)
{
	std::int64_t bits;
	std::memcpy(&bits, &x, sizeof(bits));
	return bits;
}

inline double fromBits(std::int64_t bits)
{
	double x;
	std::memcpy(&x, &bits, sizeof(bits));
	return x;
}
}

inline double fastExp(double x)
{
	using namespace fastmath;
	if (!(x > -708.0 && x < 709.0))
	{
		return std::exp(x);
	}
	double t = LOG2E * x + ROUND;
	double k = t - ROUND;
	double r = x - k * C1;
	r -= k * C2;
	double rr = r * r;
	double p = r * ((P0 * rr + P1) * rr + P2);
	double q = ((Q0 * rr + Q1) * rr + Q2) * rr + Q3;
	double e = 1.0 + 2.0 * (p / (q - p));
	// multiply by 2^k: add k to the exponent field (no overflow or
	// underflow in the guarded range); bits(t) - bits(ROUND) = k
	std::int64_t ki = bitsOf(t) - bitsOf(ROUND);
	return fromBits(bitsOf(e) + (std::int64_t) ((std::uint64_t) ki << 52));
}

/**
 * v[k] = exp(v[k] - shift) for k = 0, ..., count - 1, as fastExp gives it.
 */
inline void fastExpShifted(double * v, int count, double shift)
{
	using namespace fastmath;
	int k = 0;
#if defined(__GNUC__) || defined(__clang__)
	typedef double v2d __attribute__((vector_size(16)));
	typedef long long v2i __attribute__((vector_size(16)));
	const v2i roundBits = {bitsOf(ROUND), bitsOf(ROUND)};
	for (; k + 2 <= count; k += 2)
	{
		v2d x;
		std::memcpy(&x, v + k, sizeof(x));
		x = x - shift;
		// lanes outside (-708, 709) or NaN: std::exp below
		v2i valid = (x > -708.0) & (x < 709.0);
		v2d xc = (v2d) ((v2i) x & valid);
		v2d t = LOG2E * xc + ROUND;
		v2d kd = t - ROUND;
		v2d r = xc - kd * C1;
		r -= kd * C2;
		v2d rr = r * r;
		v2d p = r * ((P0 * rr + P1) * rr + P2);
		v2d q = ((Q0 * rr + Q1) * rr + Q2) * rr + Q3;
		v2d e = 1.0 + 2.0 * (p / (q - p));
		v2i ki = (v2i) t - roundBits;
		e = (v2d) ((v2i) e + (ki << 52));
		std::memcpy(v + k, &e, sizeof(e));
		if (!(valid[0] && valid[1]))
		{
			for (int j = 0; j < 2; j++)
			{
				if (!valid[j])
				{
					v[k + j] = std::exp(x[j]);
				}
			}
		}
	}
#endif
	for (; k < count; k++)
	{
		v[k] = fastExp(v[k] - shift);
	}
}

inline double fastLog(double x)
{
	using namespace fastmath;
	if (!(x >= DBL_MIN && x <= DBL_MAX))
	{
		return std::log(x);
	}
	// x = m 2^e with m in [0.5, 1)
	std::int64_t bits = bitsOf(x);
	int e = (int) ((bits >> 52) & 0x7ff) - 1022;
	double m = fromBits((bits & 0x000fffffffffffffLL) | 0x3fe0000000000000LL);
	const double SQRTH = 0.70710678118654752440;
	double y;
	double z;
	if (e > 2 || e < -2)
	{
		// log(1 + w) - log(1 - w) with w = (m - 1) / (m + 1)
		if (m < SQRTH)
		{
			e -= 1;
			z = m - 0.5;
			y = 0.5 * z + 0.5;
		}
		else
		{
			z = m - 0.5;
			z -= 0.5;
			y = 0.5 * m + 0.5;
		}
		double w = z / y;
		z = w * w;
		double rz = (-7.89580278884799154124E-1 * z +
			1.63866645699558079767E1) * z - 6.41409952958715622951E1;
		double sz = ((z - 3.56722798256324312549E1) * z +
			3.12093766372244180303E2) * z - 7.69691943550460008604E2;
		z = w * (z * rz / sz);
		z = z - e * 2.121944400546905827679E-4;
		z = z + w;
		z = z + e * 0.693359375;
		return z;
	}
	if (m < SQRTH)
	{
		e -= 1;
		m = 2.0 * m - 1.0;
	}
	else
	{
		m = m - 1.0;
	}
	z = m * m;
	double px = ((((1.01875663804580931796E-4 * m +
		4.97494994976747001425E-1) * m + 4.70579119878881725854E0) * m +
		1.44989225341610930846E1) * m + 1.79368678507819816313E1) * m +
		7.70838733755885391666E0;
	double qx = ((((m + 1.12873587189167450590E1) * m +
		4.52279145837532221105E1) * m + 8.29875266912776603211E1) * m +
		7.11544750618563894466E1) * m + 2.31251620126765340583E1;
	y = m * (z * px / qx);
	if (e)
	{
		y = y - e * 2.121944400546905827679E-4;
	}
	y = y - 0.5 * z;
	z = m + y;
	if (e)
	{
		z = z + e * 0.693359375;
	}
	return z;
}

}

#endif /* FASTMATH_H_ */
