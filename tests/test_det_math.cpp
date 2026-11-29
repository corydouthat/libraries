// *****************************************************************************************************************************
// test_det_math.cpp
// Deterministic Math Functions - tests
// Checks det_math.hpp: special values, identities, the run-time self-test, and the FINGERPRINT - a hash of every
// function's output bits over fixed sweeps, the same on every platform (expected values below). With --accuracy, the
// error in ulp against a higher-precision reference: float against the C library's double functions (an ambiguous
// case - the double result within 2 double ulp of a float rounding boundary - is decided with __float128), double
// against GCC's libquadmath (113-bit). The reference parts are only built with DET_TEST_QUAD (GCC on x86-64).
//	test_det_math                       specials, identities, self-test, fingerprint (exit code 1 on any failure)
//	test_det_math --accuracy [SCALE]    + accuracy sweeps (SCALE multiplies the point counts, default 1)
//	test_det_math --exhaustive [LIST]   + every float input of the one-argument float functions (LIST: names,
//	                                    e.g. "atan,exp"; the trigonometric ones take ~25 min each on 4 threads)
// Build without CMake (from the repo root):
//	g++ -std=c++20 -O2 -ffp-contract=off -DDET_TEST_QUAD -Isrc tests/test_det_math.cpp /usr/lib64/libquadmath.so.0
//		-o test_det_math
//	(any other compiler / target: without -DDET_TEST_QUAD and the library)
// Note: the sweeps' inputs are made with integer operations, exact conversions and single multiplications only, so
//       they are the same bits on every platform even if the test itself were compiled with contraction.
// Author(s): Cory Douthat (prototype drafted with Claude)
// Copyright (c) 2026 Cory Douthat, All Rights Reserved.
// *****************************************************************************************************************************

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <cmath>
#include <thread>
#include <atomic>
#include <limits>

#include "det_math.hpp"

#if defined(DET_TEST_QUAD)
// libquadmath's functions, declared here (its header is not installed everywhere the library is)
extern "C"
{
__float128 sinq(__float128);
__float128 cosq(__float128);
__float128 tanq(__float128);
__float128 atanq(__float128);
__float128 atan2q(__float128, __float128);
__float128 asinq(__float128);
__float128 acosq(__float128);
__float128 expq(__float128);
__float128 logq(__float128);
__float128 powq(__float128, __float128);
__float128 cbrtq(__float128);
}
#endif

static int fails = 0, checks = 0;

// Check()
// Print a fail line and count failures (passes are summarised)
static void Check(bool ok, const char* what)
{
	checks++;
	if (!ok)
	{
		printf("  [FAIL] %s\n", what);
		fails++;
	}
}

// -- Inputs --------------------------------------------------------------------------------------------------------------

// SplitMix64: deterministic integer random numbers
struct detRng
{
	uint64_t s;

	uint64_t next()
	{
		uint64_t z = (s += 0x9E3779B97F4A7C15ull);

		z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
		z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
		return z ^ (z >> 31);
	}
	// Uniform in [-1, 1): an integer times a power of two (exact)
	double unit() { return (double)(int64_t)(next() >> 11 << 11) * 0x1p-63; }
	// Uniform in [0, 1)
	double unit01() { return (double)(next() >> 11) * 0x1p-53; }
};

// An input sweep: N values of one kind
enum detSweep
{
	SW_PI,			// uniform [-pi, pi]
	SW_100,			// uniform [-100, 100]
	SW_LOG,			// log-uniform magnitude 2^lo .. 2^hi, both signs
	SW_PIO2,		// near multiples of pi/2 and pi/4 (|k| < 2^20): the double / float nearest k pi/4 and +- a few ulp
	SW_BITS,		// random bit patterns (every exponent, NaN, inf, subnormals)
	SW_SMALL,		// near zero and subnormals
	SW_ONE,			// near 1 (log, pow, asin / acos edges): 1 +- up to 2^-10 in ulp steps
	SW_UNIT,		// uniform [-1, 1]
	SW_EXP,			// uniform [-745, 710] (exp's range)
	SW_EXPF,		// uniform [-104, 89] (float exp's range)
	SW_POS,			// log-uniform positive 2^-1074 .. 2^1024
	SW_HUGE			// log-uniform magnitude 2^19 .. 2^1023 (Payne-Hanek)
};

// Exponent e as 2^e via bits (exact): -1074 <= e <= 1023
static double Pow2(int e)
{
	if (e >= -1022)
		return DetPow2(e);
	return DetFromBitsD((uint64_t)1 << (e + 1074));
}

// Uniform in [lo, hi): a random multiple of 2^-40 (integer arithmetic, one exact conversion and scaling)
static double IntRange(detRng& rng, int64_t lo, int64_t hi)
{
	uint64_t span = (uint64_t)(hi - lo) << 40;

	return (double)((lo << 40) + (int64_t)(rng.next() % span)) * 0x1p-40;
}

// One value of a sweep (double); float sweeps convert (exact or one rounding)
static double SweepValue(detSweep kind, detRng& rng, int lo, int hi)
{
	switch (kind)
	{
	case SW_PI: return rng.unit() * 3.141592653589793;
	case SW_100: return rng.unit() * 100.0;
	case SW_LOG:
	case SW_HUGE:
	case SW_POS:
	{
		int e = lo + (int)(rng.next() % (uint64_t)(hi - lo));
		double m = 1.0 + rng.unit01();		// [1, 2): exact (53 bits)
		double v = m * Pow2(e);

		if (kind != SW_POS && (rng.next() & 1))
			v = -v;
		return v;
	}
	case SW_PIO2:
	{
		int64_t k = (int64_t)(rng.next() % 2000000) - 1000000;
		uint64_t b;
		int64_t d = (int64_t)(rng.next() % 9) - 4;

		if (rng.next() & 1)
			k = (int64_t)(rng.next() % 64) - 32;
		b = DetBits((double)k * 0.7853981633974483);
		return DetFromBitsD(b + (uint64_t)d);
	}
	case SW_BITS: return DetFromBitsD(rng.next());
	case SW_SMALL:
	{
		int e = -1074 + (int)(rng.next() % 1060);
		double v = (1.0 + rng.unit01()) * Pow2(e > 1023 ? 1023 : e);

		if (e < -1022)
			v = DetFromBitsD(rng.next() >> 12);		// subnormal
		return (rng.next() & 1) ? -v : v;
	}
	case SW_ONE:
	{
		int64_t d = (int64_t)(rng.next() % (1ull << 43)) - (int64_t)(1ull << 42);

		return DetFromBitsD(DetBits(1.0) + (uint64_t)d);
	}
	case SW_UNIT: return rng.unit();
	case SW_EXP: return IntRange(rng, -745, 710);
	case SW_EXPF: return IntRange(rng, -104, 89);
	}
	return 0.0;
}

// -- Fingerprint ---------------------------------------------------------------------------------------------------------
// FNV-1a over the output bits

struct detHash
{
	uint64_t h = 0xCBF29CE484222325ull;

	void add(uint64_t v)
	{
		for (int i = 0; i < 8; i++)
		{
			h ^= (v >> (8 * i)) & 0xFF;
			h *= 0x100000001B3ull;
		}
	}
};

// -- Functions under test ------------------------------------------------------------------------------------------------

typedef float (*detF1)(float);
typedef double (*detD1)(double);
typedef float (*detF2)(float, float);
typedef double (*detD2)(double, double);
#if defined(DET_TEST_QUAD)
typedef __float128 (*detQ1)(__float128);
typedef __float128 (*detQ2)(__float128, __float128);
#else
typedef void* detQ1;
typedef void* detQ2;
#endif

static float SinCosS(float x) { float s, c; DetSinCos(x, &s, &c); return s; }
static float SinCosC(float x) { float s, c; DetSinCos(x, &s, &c); return c; }
static double SinCosSD(double x) { double s, c; DetSinCos(x, &s, &c); return s; }
static double SinCosCD(double x) { double s, c; DetSinCos(x, &s, &c); return c; }

#if defined(DET_TEST_QUAD)
#define DET_Q(f) f
#else
#define DET_Q(f) nullptr
#endif

// Sweeps per function (fingerprint and accuracy): kind, count (fingerprint), lo, hi (SW_LOG exponents)
struct detSweepSpec
{
	detSweep kind;
	int count;
	int lo, hi;
};

struct detFunc1
{
	const char* name;
	detF1 f;					// float version (or null)
	detD1 d;					// double version (or null)
	double (*ref)(double);		// double reference for the float version (C library)
	detQ1 q;					// quad reference
	detSweepSpec sweeps[6];
};

static const detFunc1 FUNCS1[] =
{
	{ "sin", DetSin, DetSin, ::sin, DET_Q(sinq),
		{ { SW_PI, 200000, 0, 0 }, { SW_100, 100000, 0, 0 }, { SW_PIO2, 100000, 0, 0 }, { SW_LOG, 100000, -40, 40 },
		{ SW_BITS, 50000, 0, 0 }, { SW_HUGE, 20000, 19, 1023 } } },
	{ "cos", DetCos, DetCos, ::cos, DET_Q(cosq),
		{ { SW_PI, 200000, 0, 0 }, { SW_100, 100000, 0, 0 }, { SW_PIO2, 100000, 0, 0 }, { SW_LOG, 100000, -40, 40 },
		{ SW_BITS, 50000, 0, 0 }, { SW_HUGE, 20000, 19, 1023 } } },
	{ "sincos.s", SinCosS, SinCosSD, ::sin, DET_Q(sinq),
		{ { SW_PI, 100000, 0, 0 }, { SW_100, 50000, 0, 0 }, { SW_BITS, 20000, 0, 0 } } },
	{ "sincos.c", SinCosC, SinCosCD, ::cos, DET_Q(cosq),
		{ { SW_PI, 100000, 0, 0 }, { SW_100, 50000, 0, 0 }, { SW_BITS, 20000, 0, 0 } } },
	{ "tan", DetTan, DetTan, ::tan, DET_Q(tanq),
		{ { SW_PI, 200000, 0, 0 }, { SW_100, 100000, 0, 0 }, { SW_PIO2, 100000, 0, 0 }, { SW_LOG, 100000, -40, 40 },
		{ SW_BITS, 50000, 0, 0 }, { SW_HUGE, 20000, 19, 1023 } } },
	{ "atan", DetAtan, DetAtan, ::atan, DET_Q(atanq),
		{ { SW_100, 200000, 0, 0 }, { SW_UNIT, 200000, 0, 0 }, { SW_LOG, 200000, -60, 60 }, { SW_SMALL, 50000, 0, 0 },
		{ SW_BITS, 50000, 0, 0 } } },
	{ "asin", DetAsin, DetAsin, ::asin, DET_Q(asinq),
		{ { SW_UNIT, 300000, 0, 0 }, { SW_ONE, 100000, 0, 0 }, { SW_LOG, 100000, -60, 0 }, { SW_SMALL, 50000, 0, 0 },
		{ SW_BITS, 50000, 0, 0 } } },
	{ "acos", DetAcos, DetAcos, ::acos, DET_Q(acosq),
		{ { SW_UNIT, 300000, 0, 0 }, { SW_ONE, 100000, 0, 0 }, { SW_LOG, 100000, -60, 0 }, { SW_SMALL, 50000, 0, 0 },
		{ SW_BITS, 50000, 0, 0 } } },
	{ "exp", DetExp, nullptr, ::exp, DET_Q(expq),
		{ { SW_EXPF, 300000, 0, 0 }, { SW_UNIT, 100000, 0, 0 }, { SW_LOG, 100000, -40, 7 }, { SW_SMALL, 50000, 0, 0 },
		{ SW_BITS, 50000, 0, 0 } } },
	{ "exp", nullptr, DetExp, ::exp, DET_Q(expq),
		{ { SW_EXP, 300000, 0, 0 }, { SW_UNIT, 100000, 0, 0 }, { SW_LOG, 100000, -60, 10 }, { SW_SMALL, 50000, 0, 0 },
		{ SW_BITS, 50000, 0, 0 } } },
	{ "log", DetLog, DetLog, ::log, DET_Q(logq),
		{ { SW_POS, 300000, -1074, 1024 }, { SW_ONE, 200000, 0, 0 }, { SW_100, 100000, 0, 0 }, { SW_SMALL, 50000, 0, 0 },
		{ SW_BITS, 50000, 0, 0 } } },
	{ "cbrt", DetCbrt, DetCbrt, ::cbrt, DET_Q(cbrtq),
		{ { SW_LOG, 300000, -1074, 1024 }, { SW_100, 100000, 0, 0 }, { SW_SMALL, 50000, 0, 0 }, { SW_BITS, 50000, 0, 0 } } },
};
constexpr int FUNCS1_COUNT = sizeof(FUNCS1) / sizeof(FUNCS1[0]);

// Two-argument sweeps (atan2: y, x; pow: x, y)
enum detSweep2
{
	SW2_DISC,		// atan2: uniform in [-100, 100]^2
	SW2_LOGLOG,		// both log-uniform 2^lo .. 2^hi, both signs
	SW2_DIAG,		// atan2: y = +-x +- a few ulp, and near the axes (|y| / |x| ~ 2^-30 .. 2^-20)
	SW2_BITS,		// random bit patterns for both
	SW2_POW_TYP,	// pow: x in (0, 10], y in [-10, 10]
	SW2_POW_ONE,	// pow: x near 1, |y| log-uniform 2^0 .. 2^40
	SW2_POW_RANGE,	// pow: x log-uniform 2^lo .. 2^hi, y with |y log x| up to 750 (results near overflow / underflow)
	SW2_POW_NEG,	// pow: negative x, integer y in [-60, 60]
	SW2_POW_INT		// pow: small integer x and y (exact results)
};

struct detSweepSpec2
{
	detSweep2 kind;
	int count;
	int lo, hi;
};

// One pair of a two-argument sweep (float: max_exp limits the range)
static void SweepValue2(detSweep2 kind, detRng& rng, int lo, int hi, bool is_float, double* a, double* b)
{
	switch (kind)
	{
	case SW2_DISC:
		*a = rng.unit() * 100.0;
		*b = rng.unit() * 100.0;
		return;
	case SW2_LOGLOG:
		*a = SweepValue(SW_LOG, rng, lo, hi);
		*b = SweepValue(SW_LOG, rng, lo, hi);
		return;
	case SW2_DIAG:
	{
		double x = SweepValue(SW_LOG, rng, lo, hi);
		int64_t d = (int64_t)(rng.next() % 9) - 4;
		double y;

		if (rng.next() & 1)
			y = DetFromBitsD(DetBits(x) + (uint64_t)d);
		else
			y = x * (1.0 + rng.unit01()) * Pow2(-20 - (int)(rng.next() % 11));
		if (is_float)
			y = (double)(float)y;
		if (rng.next() & 1)
			y = -y;
		if (rng.next() & 1)
		{
			*a = x;
			*b = y;
		}
		else
		{
			*a = y;
			*b = x;
		}
		return;
	}
	case SW2_BITS:
		*a = DetFromBitsD(rng.next());
		*b = DetFromBitsD(rng.next());
		if (is_float)
		{
			*a = (double)DetFromBitsF((uint32_t)rng.next());
			*b = (double)DetFromBitsF((uint32_t)rng.next());
		}
		return;
	case SW2_POW_TYP:
		*a = (rng.unit() + 1.0) * 5.0;
		*b = rng.unit() * 10.0;
		return;
	case SW2_POW_ONE:
		*a = SweepValue(SW_ONE, rng, 0, 0);
		if (is_float)
			*a = (double)DetFromBitsF(DetBits(1.0f) + (uint32_t)((int32_t)(rng.next() % 2001) - 1000));
		*b = SweepValue(SW_LOG, rng, 0, is_float ? 24 : 40);
		return;
	case SW2_POW_RANGE:
	{
		// x = 2^e m; |y| up to (is_float ? 100 : 750) / |log x| using our own log (deterministic)
		double x = SweepValue(SW_POS, rng, lo, hi);
		double l = DetLog(x);

		if (is_float)
			x = (double)(float)x;
		l = DetLog(x);
		if (l == 0.0)
			l = 1.0;
		*a = x;
		*b = rng.unit() * ((is_float ? 105.0 : 750.0) / DetAbs(l));
		return;
	}
	case SW2_POW_NEG:
		*a = -SweepValue(SW_POS, rng, -8, 8);
		*b = (double)((int)(rng.next() % 121) - 60);
		return;
	case SW2_POW_INT:
		*a = (double)((int)(rng.next() % 41) - 20);
		*b = (double)((int)(rng.next() % 31) - 10);
		return;
	}
}

struct detFunc2
{
	const char* name;
	detF2 f;
	detD2 d;
	double (*ref)(double, double);
	detQ2 q;
	detSweepSpec2 sweeps[6];
};

static const detFunc2 FUNCS2[] =
{
	{ "atan2", DetAtan2, DetAtan2, ::atan2, DET_Q(atan2q),
		{ { SW2_DISC, 300000, 0, 0 }, { SW2_LOGLOG, 200000, -60, 60 }, { SW2_LOGLOG, 50000, -1074, 1024 },
		{ SW2_DIAG, 100000, -60, 60 }, { SW2_BITS, 50000, 0, 0 } } },
	{ "pow", DetPow, nullptr, ::pow, DET_Q(powq),
		{ { SW2_POW_TYP, 300000, 0, 0 }, { SW2_POW_ONE, 100000, 0, 0 }, { SW2_POW_RANGE, 200000, -149, 128 },
		{ SW2_POW_NEG, 50000, 0, 0 }, { SW2_POW_INT, 20000, 0, 0 }, { SW2_BITS, 50000, 0, 0 } } },
	{ "pow", nullptr, DetPow, ::pow, DET_Q(powq),
		{ { SW2_POW_TYP, 300000, 0, 0 }, { SW2_POW_ONE, 100000, 0, 0 }, { SW2_POW_RANGE, 200000, -1074, 1024 },
		{ SW2_POW_NEG, 50000, 0, 0 }, { SW2_POW_INT, 20000, 0, 0 }, { SW2_BITS, 50000, 0, 0 } } },
};
constexpr int FUNCS2_COUNT = sizeof(FUNCS2) / sizeof(FUNCS2[0]);

// -- ulp error -----------------------------------------------------------------------------------------------------------

// Float ulp at a value v (exponent of |v| as a float, subnormal spacing 2^-149)
static double UlpF(double v)
{
	int e;

	v = fabs(v);
	if (v == 0.0 || std::isinf(v))
		return 0x1p-149;
	frexp(v, &e);					// v = f 2^e, f in [0.5, 1)
	if (e - 24 < -149)
		return 0x1p-149;
	if (e > 128)
		e = 128;
	return ldexp(1.0, e - 24);
}

#if defined(DET_TEST_QUAD)
static __float128 UlpD(__float128 v)
{
	int e;
	double d = (double)v;

	if (d < 0)
		d = -d;
	if (d == 0.0 || std::isinf(d))
		return (__float128)0x1p-1074;
	frexp(d, &e);
	if (e - 53 < -1074)
		return (__float128)0x1p-1074;
	if (e > 1024)
		e = 1024;
	return (__float128)ldexp(1.0, e - 53);
}
#endif

// Results agree exactly (NaN = NaN of any kind for the accuracy count: the special-value table checks the bits)
static bool SameF(float a, float b)
{
	return (std::isnan(a) && std::isnan(b)) || DetBits(a) == DetBits(b);
}

[[maybe_unused]] static bool SameD(double a, double b)
{
	return (std::isnan(a) && std::isnan(b)) || DetBits(a) == DetBits(b);
}

// Accuracy statistics of one function
struct detAcc
{
	double max_ulp = 0.0;
	double worst_x = 0.0, worst_y = 0.0;
	uint64_t n = 0, cr = 0;

	void add(double ulp, bool is_cr, double x, double y)
	{
		n++;
		if (is_cr)
			cr++;
		if (ulp > max_ulp)
		{
			max_ulp = ulp;
			worst_x = x;
			worst_y = y;
		}
	}
	void merge(const detAcc& b)
	{
		n += b.n;
		cr += b.cr;
		if (b.max_ulp > max_ulp)
		{
			max_ulp = b.max_ulp;
			worst_x = b.worst_x;
			worst_y = b.worst_y;
		}
	}
	void print(const char* name, const char* type, bool two) const
	{
		if (two)
			printf("  %-9s %-6s max %.3f ulp at (%a, %a)  correctly rounded %.6f %%  (%llu of %llu not)\n", name, type,
				max_ulp, worst_x, worst_y, n ? 100.0 * (double)cr / (double)n : 0.0, (unsigned long long)(n - cr),
				(unsigned long long)n);
		else
			printf("  %-9s %-6s max %.3f ulp at %a  correctly rounded %.6f %%  (%llu of %llu not)\n", name, type,
				max_ulp, worst_x, n ? 100.0 * (double)cr / (double)n : 0.0, (unsigned long long)(n - cr),
				(unsigned long long)n);
	}
};

// Float result r for input x: error against the correctly rounded float of the exact value (ref: the C library's
// double function; near a float rounding boundary the quad reference decides)
[[maybe_unused]] static void AccF1(const detFunc1& fn, float x, float r, detAcc& acc)
{
	double ref = fn.ref((double)x);
	float cr = (float)ref;
	double ulp;

	if (std::isnan(ref) || std::isnan(r))
	{
		acc.add(SameF(r, cr) ? 0.0 : 1e9, SameF(r, cr), x, 0);
		return;
	}
#if defined(DET_TEST_QUAD)
	{
		// Ambiguous: ref within 2 double ulp of the midpoint between cr and its neighbour
		double u = UlpF(ref);
		double mid = (double)cr + (ref > (double)cr ? 0.5 : -0.5) * u;

		if (fabs(ref - mid) <= 4.0 * fabs(ref) * 0x1p-53)
		{
			__float128 q = fn.q((__float128)x);

			ref = (double)q;
			cr = (float)q;
		}
	}
#endif
	if (std::isinf(cr) && std::isinf(r) && cr == r)
	{
		acc.add(0.0, true, x, 0);
		return;
	}
	ulp = fabs((double)r - ref) / UlpF(ref);
	if (getenv("DET_TEST_SHOW") && !SameF(r, cr))
		printf("    not correctly rounded: %s(%a) = %a, correctly rounded %a (ref %a)\n", fn.name, x, r, cr, ref);
	acc.add(ulp, SameF(r, cr), x, 0);
}

// Two-argument float (as AccF1)
[[maybe_unused]] static void AccF2(const detFunc2& fn, float a, float b, float r, detAcc& acc)
{
	double ref = fn.ref((double)a, (double)b);
	float cr = (float)ref;
	double ulp;

	if (std::isnan(ref) || std::isnan(r))
	{
		acc.add(SameF(r, cr) ? 0.0 : 1e9, SameF(r, cr), a, b);
		return;
	}
#if defined(DET_TEST_QUAD)
	{
		double u = UlpF(ref);
		double mid = (double)cr + (ref > (double)cr ? 0.5 : -0.5) * u;

		if (fabs(ref - mid) <= 4.0 * fabs(ref) * 0x1p-53)
		{
			__float128 q = fn.q((__float128)a, (__float128)b);

			ref = (double)q;
			cr = (float)q;
		}
	}
#endif
	if (std::isinf(cr) && std::isinf(r) && cr == r)
	{
		acc.add(0.0, true, a, b);
		return;
	}
	if (std::isinf(cr) || std::isinf(r))
	{
		acc.add(1e9, false, a, b);
		return;
	}
	ulp = fabs((double)r - ref) / UlpF(ref);
	if (getenv("DET_TEST_SHOW") && !SameF(r, cr))
		printf("    not correctly rounded: %s(%a, %a) = %a, correctly rounded %a\n", fn.name, a, b, r, cr);
	acc.add(ulp, SameF(r, cr), a, b);
}

#if defined(DET_TEST_QUAD)
static void AccD2(const detFunc2& fn, double a, double b, double r, detAcc& acc)
{
	__float128 q = fn.q((__float128)a, (__float128)b);
	double cr = (double)q;
	__float128 d;

	if (std::isnan(cr) || std::isnan(r) || std::isinf(cr) || std::isinf(r))
	{
		acc.add(SameD(r, cr) ? 0.0 : 1e9, SameD(r, cr), a, b);
		return;
	}
	d = (__float128)r - q;
	if (d < 0)
		d = -d;
	if (getenv("DET_TEST_SHOW") && !SameD(r, cr))
		printf("    not correctly rounded: %s(%a, %a) = %a, correctly rounded %a\n", fn.name, a, b, r, cr);
	acc.add((double)(d / UlpD(q)), SameD(r, cr), a, b);
}
#endif

#if defined(DET_TEST_QUAD)
// Double result r for input x against the quad reference
static void AccD1(const detFunc1& fn, double x, double r, detAcc& acc)
{
	__float128 q = fn.q((__float128)x);
	double cr = (double)q;
	__float128 d;

	if (std::isnan(cr) || std::isnan(r) || std::isinf(cr))
	{
		acc.add(SameD(r, cr) ? 0.0 : 1e9, SameD(r, cr), x, 0);
		return;
	}
	d = (__float128)r - q;
	if (d < 0)
		d = -d;
	acc.add((double)(d / UlpD(q)), SameD(r, cr), x, 0);
}
#endif

// -- Specials ------------------------------------------------------------------------------------------------------------

static const float NANF = DetNanF();
static const float INFF = DetInfF();
static const double NAND = DetNanD();
static const double INFD = DetInfD();

static void SpecF1(const char* name, detF1 f, float x, float expect)
{
	float r = f(x);
	char buf[160];

	snprintf(buf, sizeof(buf), "%s(%a) = %a (bits %08X), expected %a (bits %08X)", name, x, r, DetBits(r), expect,
		DetBits(expect));
	Check(DetBits(r) == DetBits(expect), buf);
}

static void SpecD1(const char* name, detD1 f, double x, double expect)
{
	double r = f(x);
	char buf[200];

	snprintf(buf, sizeof(buf), "%s(%a) = %a (bits %016llX), expected %a (bits %016llX)", name, x, r,
		(unsigned long long)DetBits(r), expect, (unsigned long long)DetBits(expect));
	Check(DetBits(r) == DetBits(expect), buf);
}

static void SpecF2(const char* name, detF2 f, float a, float b, float expect)
{
	float r = f(a, b);
	char buf[200];

	snprintf(buf, sizeof(buf), "%s(%a, %a) = %a (bits %08X), expected %a (bits %08X)", name, a, b, r, DetBits(r), expect,
		DetBits(expect));
	Check(DetBits(r) == DetBits(expect), buf);
}

static void SpecD2(const char* name, detD2 f, double a, double b, double expect)
{
	double r = f(a, b);
	char buf[200];

	snprintf(buf, sizeof(buf), "%s(%a, %a) = %a (bits %016llX), expected %a (bits %016llX)", name, a, b, r,
		(unsigned long long)DetBits(r), expect, (unsigned long long)DetBits(expect));
	Check(DetBits(r) == DetBits(expect), buf);
}

// One table for float and double: the same cases in both types
template <typename T>
static void SpecialsT(void (*s1)(const char*, T (*)(T), T, T), void (*s2)(const char*, T (*)(T, T), T, T, T),
	T nan, T inf, T pi, T pio2, T pio4)
{
	T (*sin_)(T) = DetSin;
	T (*cos_)(T) = DetCos;
	T (*tan_)(T) = DetTan;
	T (*atan_)(T) = DetAtan;
	T (*asin_)(T) = DetAsin;
	T (*acos_)(T) = DetAcos;
	T (*exp_)(T) = DetExp;
	T (*log_)(T) = DetLog;
	T (*cbrt_)(T) = DetCbrt;
	T (*atan2_)(T, T) = DetAtan2;
	T (*pow_)(T, T) = DetPow;
	T z = (T)0, one = (T)1, two = (T)2, three = (T)3, half = (T)0.5;
	T tiny = std::numeric_limits<T>::denorm_min();
	T big = std::numeric_limits<T>::max();

	s1("sin", sin_, z, z); s1("sin", sin_, -z, -z); s1("sin", sin_, inf, nan); s1("sin", sin_, -inf, nan);
	s1("sin", sin_, nan, nan); s1("sin", sin_, -nan, nan); s1("sin", sin_, tiny, tiny); s1("sin", sin_, -tiny, -tiny);
	s1("cos", cos_, z, one); s1("cos", cos_, -z, one); s1("cos", cos_, inf, nan); s1("cos", cos_, nan, nan);
	s1("cos", cos_, tiny, one);
	s1("tan", tan_, z, z); s1("tan", tan_, -z, -z); s1("tan", tan_, inf, nan); s1("tan", tan_, nan, nan);
	s1("tan", tan_, -tiny, -tiny);
	s1("atan", atan_, z, z); s1("atan", atan_, -z, -z); s1("atan", atan_, inf, pio2); s1("atan", atan_, -inf, -pio2);
	s1("atan", atan_, nan, nan); s1("atan", atan_, one, pio4); s1("atan", atan_, -one, -pio4);
	s1("atan", atan_, tiny, tiny); s1("atan", atan_, big, pio2);
	s1("asin", asin_, z, z); s1("asin", asin_, -z, -z); s1("asin", asin_, one, pio2); s1("asin", asin_, -one, -pio2);
	s1("asin", asin_, two, nan); s1("asin", asin_, -two, nan); s1("asin", asin_, inf, nan); s1("asin", asin_, nan, nan);
	s1("asin", asin_, tiny, tiny);
	s1("acos", acos_, one, z); s1("acos", acos_, -one, pi); s1("acos", acos_, z, pio2); s1("acos", acos_, -z, pio2);
	s1("acos", acos_, two, nan); s1("acos", acos_, -inf, nan); s1("acos", acos_, nan, nan);
	s1("exp", exp_, z, one); s1("exp", exp_, -z, one); s1("exp", exp_, inf, inf); s1("exp", exp_, -inf, z);
	s1("exp", exp_, nan, nan); s1("exp", exp_, big, inf); s1("exp", exp_, -big, z);
	s1("exp", exp_, (T)1000, inf); s1("exp", exp_, (T)-1000, z);
	s1("log", log_, one, z); s1("log", log_, z, -inf); s1("log", log_, -z, -inf); s1("log", log_, -one, nan);
	s1("log", log_, inf, inf); s1("log", log_, -inf, nan); s1("log", log_, nan, nan);
	s1("cbrt", cbrt_, z, z); s1("cbrt", cbrt_, -z, -z); s1("cbrt", cbrt_, inf, inf); s1("cbrt", cbrt_, -inf, -inf);
	s1("cbrt", cbrt_, nan, nan); s1("cbrt", cbrt_, (T)27, three); s1("cbrt", cbrt_, (T)-8, -two);
	s1("cbrt", cbrt_, (T)0.125, half);
	// atan2 (C Annex F.10.1.4)
	s2("atan2", atan2_, z, -z, pi); s2("atan2", atan2_, -z, -z, -pi); s2("atan2", atan2_, z, z, z);
	s2("atan2", atan2_, -z, z, -z); s2("atan2", atan2_, z, -one, pi); s2("atan2", atan2_, -z, -one, -pi);
	s2("atan2", atan2_, z, one, z); s2("atan2", atan2_, -z, one, -z); s2("atan2", atan2_, -one, z, -pio2);
	s2("atan2", atan2_, -one, -z, -pio2); s2("atan2", atan2_, one, z, pio2); s2("atan2", atan2_, one, -z, pio2);
	s2("atan2", atan2_, one, -inf, pi); s2("atan2", atan2_, -one, -inf, -pi); s2("atan2", atan2_, one, inf, z);
	s2("atan2", atan2_, -one, inf, -z); s2("atan2", atan2_, inf, one, pio2); s2("atan2", atan2_, -inf, one, -pio2);
	s2("atan2", atan2_, inf, -inf, (T)3 * pio4); s2("atan2", atan2_, -inf, -inf, -((T)3 * pio4));
	s2("atan2", atan2_, inf, inf, pio4); s2("atan2", atan2_, -inf, inf, -pio4);
	s2("atan2", atan2_, nan, one, nan); s2("atan2", atan2_, one, nan, nan); s2("atan2", atan2_, -nan, -nan, nan);
	s2("atan2", atan2_, one, one, pio4); s2("atan2", atan2_, -one, -one, -((T)3 * pio4));
	s2("atan2", atan2_, tiny, one, tiny); s2("atan2", atan2_, big, big, pio4); s2("atan2", atan2_, tiny, tiny, pio4);
	// pow (C Annex F.10.4.4)
	s2("pow", pow_, nan, z, one); s2("pow", pow_, nan, -z, one); s2("pow", pow_, one, nan, one);
	s2("pow", pow_, one, inf, one); s2("pow", pow_, -one, inf, one); s2("pow", pow_, -one, -inf, one);
	s2("pow", pow_, nan, one, nan); s2("pow", pow_, two, nan, nan);
	s2("pow", pow_, z, -three, inf); s2("pow", pow_, -z, -three, -inf); s2("pow", pow_, z, -two, inf);
	s2("pow", pow_, -z, -two, inf); s2("pow", pow_, -z, -half, inf); s2("pow", pow_, z, -inf, inf);
	s2("pow", pow_, -z, -inf, inf); s2("pow", pow_, z, three, z); s2("pow", pow_, -z, three, -z);
	s2("pow", pow_, -z, two, z); s2("pow", pow_, -z, half, z); s2("pow", pow_, -z, inf, z);
	s2("pow", pow_, half, inf, z); s2("pow", pow_, two, inf, inf); s2("pow", pow_, half, -inf, inf);
	s2("pow", pow_, two, -inf, z); s2("pow", pow_, -half, inf, z); s2("pow", pow_, -two, -inf, z);
	s2("pow", pow_, -inf, -three, -z); s2("pow", pow_, -inf, -two, z); s2("pow", pow_, -inf, -half, z);
	s2("pow", pow_, -inf, three, -inf); s2("pow", pow_, -inf, two, inf); s2("pow", pow_, -inf, half, inf);
	s2("pow", pow_, inf, -half, z); s2("pow", pow_, inf, half, inf);
	s2("pow", pow_, -two, half, nan); s2("pow", pow_, -two, -half, nan); s2("pow", pow_, -two, three, (T)-8);
	s2("pow", pow_, -two, two, (T)4); s2("pow", pow_, two, (T)10, (T)1024); s2("pow", pow_, (T)3, (T)5, (T)243);
	s2("pow", pow_, (T)10, (T)-2, (T)0.01); s2("pow", pow_, (T)4, half, two); s2("pow", pow_, two, (T)-1, half);
	s2("pow", pow_, big, two, inf); s2("pow", pow_, big, -two, z); s2("pow", pow_, -big, three, -inf);
}

static void Specials()
{
	const float PIF = (float)DET_PI_HI;

	printf("Special values\n");
	int before = fails;
	SpecialsT<float>(SpecF1, SpecF2, NANF, INFF, (float)DET_PI_HI, (float)DET_PIO2_HI, (float)DET_PIO4_HI);
	SpecialsT<double>(SpecD1, SpecD2, NAND, INFD, DET_PI_HI, DET_PIO2_HI, DET_PIO4_HI);
	// float sin / cos / tan
	SpecF1("sin", DetSin, 0.0f, 0.0f);
	SpecF1("sin", DetSin, -0.0f, -0.0f);
	SpecF1("sin", DetSin, INFF, NANF);
	SpecF1("sin", DetSin, -INFF, NANF);
	SpecF1("sin", DetSin, NANF, NANF);
	SpecF1("sin", DetSin, -NANF, NANF);
	SpecF1("sin", DetSin, 0x1p-149f, 0x1p-149f);
	SpecF1("sin", DetSin, -0x1p-149f, -0x1p-149f);
	SpecF1("cos", DetCos, 0.0f, 1.0f);
	SpecF1("cos", DetCos, -0.0f, 1.0f);
	SpecF1("cos", DetCos, INFF, NANF);
	SpecF1("cos", DetCos, NANF, NANF);
	SpecF1("tan", DetTan, 0.0f, 0.0f);
	SpecF1("tan", DetTan, -0.0f, -0.0f);
	SpecF1("tan", DetTan, INFF, NANF);
	SpecF1("tan", DetTan, NANF, NANF);
	(void)PIF;
	// DET_SPECIALS_MORE
	printf("  %d checks, %d failed\n", checks, fails - before);
}

// -- Identities ----------------------------------------------------------------------------------------------------------

static void Identities()
{
	detRng rng{ 12345 };
	double worst_pyth = 0.0;
	bool mono = true;
	int before = fails;
	char buf[160];

	printf("Identities\n");
	// sin^2 + cos^2 = 1 (float: within 2^-22)
	for (int i = 0; i < 200000; i++)
	{
		float x = (float)(rng.unit() * 100.0), s, c;
		double e;

		DetSinCos(x, &s, &c);
		e = fabs((double)s * s + (double)c * c - 1.0);
		if (e > worst_pyth)
			worst_pyth = e;
	}
	snprintf(buf, sizeof(buf), "float sin^2 + cos^2 - 1 = %g (limit 2^-22)", worst_pyth);
	Check(worst_pyth <= 0x1p-22, buf);
	printf("  float  |sin^2 + cos^2 - 1| max %.3g\n", worst_pyth);
	// Monotonic (every 97th float and its neighbour): sin on [0, pi/2], cos on [0, pi] (odd / even by construction)
	for (float x = 0x1p-100f; x < 1.5707963f; x = DetFromBitsF(DetBits(x) + 97))
		if (DetSin(DetFromBitsF(DetBits(x) + 1)) < DetSin(x))
			mono = false;
	Check(mono, "float sin monotonic on [0, pi/2]");
	mono = true;
	for (float x = 0x1p-100f; x < 3.1415925f; x = DetFromBitsF(DetBits(x) + 97))
		if (DetCos(DetFromBitsF(DetBits(x) + 1)) > DetCos(x))
			mono = false;
	Check(mono, "float cos monotonic on (0, pi)");
	// double: sin^2 + cos^2 = 1 within 2^-51; atan2(sin t, cos t) = t; exp(log x) = x; float the same
	{
		double wp = 0.0, wa = 0.0, we = 0.0, wfa = 0.0, wfe = 0.0;

		for (int i = 0; i < 200000; i++)
		{
			double t = rng.unit() * 3.14159, s, c, e, x;
			float tf = (float)t, sf, cf, xf;

			DetSinCos(t, &s, &c);
			e = fabs((s * s + c * c) - 1.0);
			wp = e > wp ? e : wp;
			e = fabs(DetAtan2(s, c) - t) / fabs(t);
			wa = e > wa ? e : wa;
			DetSinCos(tf, &sf, &cf);
			e = fabs((double)DetAtan2(sf, cf) - (double)tf) / fabs((double)tf);
			wfa = e > wfa ? e : wfa;
			x = SweepValue(SW_POS, rng, -1000, 1000);
			e = fabs(DetExp(DetLog(x)) - x) / x;
			we = e > we ? e : we;
			xf = (float)SweepValue(SW_POS, rng, -120, 120);
			e = fabs((double)DetExp(DetLog(xf)) - (double)xf) / (double)xf;
			wfe = e > wfe ? e : wfe;
		}
		printf("  double |sin^2 + cos^2 - 1| max %.3g; atan2(sin t, cos t) vs t relative %.3g; exp(log x) vs x %.3g\n",
			wp, wa, we);
		printf("  float  atan2(sin t, cos t) vs t relative %.3g; exp(log x) vs x %.3g\n", wfa, wfe);
		Check(wp <= 0x1p-51, "double sin^2 + cos^2 = 1 within 2^-51");
		Check(wa <= 0x1p-50, "double atan2(sin t, cos t) = t within 2^-50 relative");
		Check(wfa <= 0x1p-21, "float atan2(sin t, cos t) = t within 2^-21 relative");
		// exp(log x): log's rounding is amplified by |log x| (up to 709): limit 2^-52 * 710 * 2
		Check(we <= 0x1p-52 * 1500.0, "double exp(log x) = x within 2^-52 |log x|");
		Check(wfe <= 0x1p-23 * 100.0, "float exp(log x) = x within 2^-23 |log x|");
	}
	// The compile-time square root (digit by digit) = the run-time one (IEEE, correctly rounded)
	{
		bool ok = true;

		for (int i = 0; i < 1000000 && ok; i++)
		{
			double x = i & 1 ? SweepValue(SW_POS, rng, -1074, 1024) : DetAbs(SweepValue(SW_SMALL, rng, 0, 0));

			ok = DetBits(DetSqrtExact(x)) == DetBits(std::sqrt(x));
			if (!ok)
				printf("  sqrt(%a): constexpr %a, run time %a\n", x, DetSqrtExact(x), std::sqrt(x));
		}
		Check(ok, "DetSqrtExact = std::sqrt (1 M inputs, normal and subnormal)");
	}
	// Monotonic samples (each value and the next float up): atan, exp, log, cbrt, asin increasing; acos decreasing
	{
		bool ok[6] = { true, true, true, true, true, true };

		for (int i = 0; i < 300000; i++)
		{
			float x = (float)SweepValue(SW_LOG, rng, -60, 60), n = DetFromBitsF(DetBits(x) + 1);
			float u = (float)rng.unit(), un = DetFromBitsF(DetBits(u) + 1);
			float e = (float)SweepValue(SW_EXPF, rng, 0, 0), en = DetFromBitsF(DetBits(e) + (e < 0 ? -1 : 1));

			if (x < 0)
			{
				float t = x;

				x = DetFromBitsF(DetBits(t) + 1);
				n = t;
			}
			if (u < 0)
			{
				float t = u;

				u = DetFromBitsF(DetBits(t) + 1);
				un = t;
			}
			if (DetAtan(n) < DetAtan(x))
				ok[0] = false;
			if (DetExp(en) < DetExp(e))
				ok[1] = false;
			if (x > 0 && DetLog(n) < DetLog(x))
				ok[2] = false;
			if (DetCbrt(n) < DetCbrt(x))
				ok[3] = false;
			if (un <= 1.0f && DetAsin(un) < DetAsin(u))
				ok[4] = false;
			if (un <= 1.0f && DetAcos(un) > DetAcos(u))
				ok[5] = false;
		}
		Check(ok[0], "float atan monotonic (samples)");
		Check(ok[1], "float exp monotonic (samples)");
		Check(ok[2], "float log monotonic (samples)");
		Check(ok[3], "float cbrt monotonic (samples)");
		Check(ok[4], "float asin monotonic (samples)");
		Check(ok[5], "float acos monotonic (samples)");
	}
	printf("  %d checks failed\n", fails - before);
}

// -- Fingerprint ---------------------------------------------------------------------------------------------------------

struct detExpected
{
	const char* name;
	const char* type;
	uint64_t hash;
};

// Expected fingerprints (GCC -O2 on x86-64 Linux; every platform must give these)
static const detExpected EXPECTED[] =
{
	{ "sin", "float", 0xb2a83920c3e3398aull },
	{ "sin", "double", 0xdf26d788bf831f34ull },
	{ "cos", "float", 0x1c4b048af26ceebfull },
	{ "cos", "double", 0x9ca2e0952b5e5358ull },
	{ "sincos.s", "float", 0xd0aa1327bfe78af9ull },
	{ "sincos.s", "double", 0xf9e07ae415c9926cull },
	{ "sincos.c", "float", 0x93083f3016bbd778ull },
	{ "sincos.c", "double", 0xe6cb02faef5313bdull },
	{ "tan", "float", 0x0a7472b9e6d93a83ull },
	{ "tan", "double", 0x4b623d8e729c9328ull },
	{ "atan", "float", 0x9350d9417da5bd8aull },
	{ "atan", "double", 0x37ff160a6aea0519ull },
	{ "asin", "float", 0x47703fde65218b7aull },
	{ "asin", "double", 0xb3e0ba50388b827dull },
	{ "acos", "float", 0x21b558c978566ac0ull },
	{ "acos", "double", 0xa1b01dcb28607a6aull },
	{ "exp", "float", 0xe075f404d7a9caa9ull },
	{ "exp", "double", 0xda3f9be139b52b6aull },
	{ "log", "float", 0x7b37a781bfc7158full },
	{ "log", "double", 0x58fd1e6f1b666761ull },
	{ "cbrt", "float", 0xf56b984715360c33ull },
	{ "cbrt", "double", 0x76e560cb50af0d84ull },
	{ "atan2", "float", 0x3545b7ec06d29674ull },
	{ "atan2", "double", 0x7a2a9020bd82a74dull },
	{ "pow", "float", 0xabf6d93b14f5431aull },
	{ "pow", "double", 0x2c8eb0d0922ef207ull },
	{ nullptr, nullptr, 0 }
};

static uint64_t Expected(const char* name, const char* type)
{
	for (int i = 0; EXPECTED[i].name; i++)
		if (strcmp(EXPECTED[i].name, name) == 0 && strcmp(EXPECTED[i].type, type) == 0)
			return EXPECTED[i].hash;
	return 0;
}

static uint64_t total_hash_f = 0, total_hash_d = 0;

static void FingerprintOne(const char* name, const char* type, uint64_t h)
{
	uint64_t e = Expected(name, type);
	char buf[160];

	printf("  FP %-9s %-6s %016llx %s\n", name, type, (unsigned long long)h, e == 0 ? "(no expected value)" :
		e == h ? "SAME" : "DIFFERENT");
	snprintf(buf, sizeof(buf), "fingerprint %s %s", name, type);
	if (e != 0)
		Check(e == h, buf);
}

static void Fingerprints()
{
	detHash all_f, all_d;

	printf("Fingerprints (hash of output bits over fixed sweeps)\n");
	for (int i = 0; i < FUNCS1_COUNT; i++)
	{
		const detFunc1& fn = FUNCS1[i];
		detRng rng{ 1000 + (uint64_t)i };
		detHash hf, hd;

		for (int s = 0; s < 6 && fn.sweeps[s].count; s++)
			for (int j = 0; j < fn.sweeps[s].count; j++)
			{
				double v = SweepValue(fn.sweeps[s].kind, rng, fn.sweeps[s].lo, fn.sweeps[s].hi);

				if (fn.f)
					hf.add(DetBits(fn.f((float)v)));
				if (fn.d)
					hd.add(DetBits(fn.d(v)));
			}
		if (fn.f)
		{
			FingerprintOne(fn.name, "float", hf.h);
			all_f.add(hf.h);
		}
		if (fn.d)
		{
			FingerprintOne(fn.name, "double", hd.h);
			all_d.add(hd.h);
		}
	}
	for (int i = 0; i < FUNCS2_COUNT; i++)
	{
		const detFunc2& fn = FUNCS2[i];
		detRng rng{ 2000 + (uint64_t)i };
		detHash hf, hd;

		for (int s = 0; s < 6 && fn.sweeps[s].count; s++)
			for (int j = 0; j < fn.sweeps[s].count; j++)
			{
				double a = 0.0, b = 0.0;

				SweepValue2(fn.sweeps[s].kind, rng, fn.sweeps[s].lo, fn.sweeps[s].hi, fn.f != nullptr, &a, &b);
				if (fn.f)
					hf.add(DetBits(fn.f((float)a, (float)b)));
				if (fn.d)
					hd.add(DetBits(fn.d(a, b)));
			}
		if (fn.f)
		{
			FingerprintOne(fn.name, "float", hf.h);
			all_f.add(hf.h);
		}
		if (fn.d)
		{
			FingerprintOne(fn.name, "double", hd.h);
			all_d.add(hd.h);
		}
	}
	total_hash_f = all_f.h;
	total_hash_d = all_d.h;
	printf("  FP ALL       float  %016llx\n", (unsigned long long)total_hash_f);
	printf("  FP ALL       double %016llx\n", (unsigned long long)total_hash_d);
}

// -- Accuracy ------------------------------------------------------------------------------------------------------------
#if defined(DET_TEST_QUAD)

static void Accuracy(int scale)
{
	printf("Accuracy (scale %d)\n", scale);
	for (int i = 0; i < FUNCS1_COUNT; i++)
	{
		const detFunc1& fn = FUNCS1[i];
		detRng rng{ 5000 + (uint64_t)i };
		detAcc af, ad;

		for (int s = 0; s < 6 && fn.sweeps[s].count; s++)
			for (int j = 0; j < fn.sweeps[s].count * scale * 5; j++)
			{
				double v = SweepValue(fn.sweeps[s].kind, rng, fn.sweeps[s].lo, fn.sweeps[s].hi);

				if (fn.f)
					AccF1(fn, (float)v, fn.f((float)v), af);
#if defined(DET_TEST_QUAD)
				if (fn.d)
					AccD1(fn, v, fn.d(v), ad);
#endif
			}
		if (fn.f)
			af.print(fn.name, "float", false);
		if (fn.d)
			ad.print(fn.name, "double", false);
	}
	for (int i = 0; i < FUNCS2_COUNT; i++)
	{
		const detFunc2& fn = FUNCS2[i];
		detRng rng{ 6000 + (uint64_t)i };
		detAcc af, ad;

		for (int s = 0; s < 6 && fn.sweeps[s].count; s++)
			for (int j = 0; j < fn.sweeps[s].count * scale * 5; j++)
			{
				double a, b;

				SweepValue2(fn.sweeps[s].kind, rng, fn.sweeps[s].lo, fn.sweeps[s].hi, fn.f != nullptr, &a, &b);
				if (fn.f)
					AccF2(fn, (float)a, (float)b, fn.f((float)a, (float)b), af);
#if defined(DET_TEST_QUAD)
				if (fn.d)
					AccD2(fn, a, b, fn.d(a, b), ad);
#endif
			}
		if (fn.f)
			af.print(fn.name, "float", true);
		if (fn.d)
			ad.print(fn.name, "double", true);
	}
}

// Every float (one-argument float functions), 4 threads
static void Exhaustive(const char* only)
{
	printf("Exhaustive (every float input)\n");
	for (int i = 0; i < FUNCS1_COUNT; i++)
	{
		const detFunc1& fn = FUNCS1[i];
		detAcc parts[4];
		std::thread th[4];

		if (!fn.f || (only && !strstr(only, fn.name)))
			continue;
		for (int t = 0; t < 4; t++)
			th[t] = std::thread([&, t]()
			{
				for (uint64_t b = (uint64_t)t << 30; b < ((uint64_t)t + 1) << 30; b++)
				{
					float x = DetFromBitsF((uint32_t)b);

					AccF1(fn, x, fn.f(x), parts[t]);
				}
			});
		for (int t = 0; t < 4; t++)
		{
			th[t].join();
			if (t)
				parts[0].merge(parts[t]);
		}
		parts[0].print(fn.name, "float", false);
		fflush(stdout);
	}
}

#endif

int main(int argc, char** argv)
{
	bool accuracy = false, exhaustive = false;
	const char* only = nullptr;
	int scale = 1;

	for (int i = 1; i < argc; i++)
	{
		if (strcmp(argv[i], "--accuracy") == 0)
		{
			accuracy = true;
			if (i + 1 < argc && argv[i + 1][0] != '-')
				scale = atoi(argv[++i]);
		}
		else if (strcmp(argv[i], "--exhaustive") == 0)
		{
			exhaustive = true;
			if (i + 1 < argc && argv[i + 1][0] != '-')
				only = argv[++i];
		}
	}
	printf("det_math tests\n");
	printf("Self-test: %s\n", DetMathSelfTest() ? "PASS" : "FAIL");
	Check(DetMathSelfTest(), "DetMathSelfTest()");
	Specials();
	Identities();
	Fingerprints();
#if defined(DET_TEST_QUAD)
	if (accuracy)
		Accuracy(scale);
	if (exhaustive)
		Exhaustive(only);
#else
	if (accuracy || exhaustive)
		printf("--accuracy / --exhaustive need a DET_TEST_QUAD build (GCC, libquadmath)\n");
	(void)scale;
#endif
	printf("%s: %d failures\n", fails ? "FAILED" : "PASSED", fails);

	return fails ? 1 : 0;
}
