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
//	test_det_math --exhaustive          + every float input of the one-argument float functions (minutes)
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

static int fails = 0;

// Check()
// Print a fail line and count failures (passes are summarised)
static void Check(bool ok, const char* what)
{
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
	{ "sin", DetSin, nullptr, ::sin, DET_Q(sinq),
		{ { SW_PI, 200000, 0, 0 }, { SW_100, 100000, 0, 0 }, { SW_PIO2, 100000, 0, 0 }, { SW_LOG, 100000, -40, 40 },
		{ SW_BITS, 50000, 0, 0 }, { SW_HUGE, 20000, 19, 128 } } },
	{ "cos", DetCos, nullptr, ::cos, DET_Q(cosq),
		{ { SW_PI, 200000, 0, 0 }, { SW_100, 100000, 0, 0 }, { SW_PIO2, 100000, 0, 0 }, { SW_LOG, 100000, -40, 40 },
		{ SW_BITS, 50000, 0, 0 }, { SW_HUGE, 20000, 19, 128 } } },
	{ "sincos.s", SinCosS, nullptr, ::sin, DET_Q(sinq),
		{ { SW_PI, 100000, 0, 0 }, { SW_100, 50000, 0, 0 }, { SW_BITS, 20000, 0, 0 } } },
	{ "sincos.c", SinCosC, nullptr, ::cos, DET_Q(cosq),
		{ { SW_PI, 100000, 0, 0 }, { SW_100, 50000, 0, 0 }, { SW_BITS, 20000, 0, 0 } } },
	{ "tan", DetTan, nullptr, ::tan, DET_Q(tanq),
		{ { SW_PI, 200000, 0, 0 }, { SW_100, 100000, 0, 0 }, { SW_PIO2, 100000, 0, 0 }, { SW_LOG, 100000, -40, 40 },
		{ SW_BITS, 50000, 0, 0 }, { SW_HUGE, 20000, 19, 128 } } },
	// DET_FUNCS1_MORE
};
constexpr int FUNCS1_COUNT = sizeof(FUNCS1) / sizeof(FUNCS1[0]);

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

static bool SameD(double a, double b)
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
static void AccF1(const detFunc1& fn, float x, float r, detAcc& acc)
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

static void Specials()
{
	const float PIF = (float)DET_PI_HI;

	printf("Special values\n");
	int before = fails;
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
	printf("  %d checks failed\n", fails - before);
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
	// DET_IDENTITIES_MORE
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
	// DET_EXPECTED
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
	// DET_FINGERPRINT_MORE
	total_hash_f = all_f.h;
	total_hash_d = all_d.h;
	printf("  FP ALL       float  %016llx\n", (unsigned long long)total_hash_f);
	printf("  FP ALL       double %016llx\n", (unsigned long long)total_hash_d);
}

// -- Accuracy ------------------------------------------------------------------------------------------------------------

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
	// DET_ACCURACY_MORE
}

// Every float (one-argument float functions), 4 threads
static void Exhaustive()
{
	printf("Exhaustive (every float input)\n");
	for (int i = 0; i < FUNCS1_COUNT; i++)
	{
		const detFunc1& fn = FUNCS1[i];
		detAcc parts[4];
		std::thread th[4];

		if (!fn.f)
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

int main(int argc, char** argv)
{
	bool accuracy = false, exhaustive = false;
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
			exhaustive = true;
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
		Exhaustive();
#else
	if (accuracy || exhaustive)
		printf("--accuracy / --exhaustive need a DET_TEST_QUAD build (GCC, libquadmath)\n");
#endif
	printf("%s: %d failures\n", fails ? "FAILED" : "PASSED", fails);

	return fails ? 1 : 0;
}
