// *****************************************************************************************************************************
// bench_det_math.cpp
// Deterministic Math Functions - benchmark
// ns per call, the platform's maths function (C library) against det_math.hpp's, float and double, over realistic
// input distributions. A tight loop over 4096 precomputed inputs (in L1 cache), the result bits folded into an XOR so
// nothing is optimised away and no floating-point dependency chain limits the loop; 9 repetitions, the median.
// Build without CMake (from the repo root):
//	g++ -std=c++20 -O3 -ffp-contract=off -Isrc tests/bench_det_math.cpp -o bench_det_math
// Author(s): Cory Douthat (prototype drafted with Claude)
// Copyright (c) 2026 Cory Douthat, All Rights Reserved.
// *****************************************************************************************************************************

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <cmath>
#include <math.h>
#include <chrono>
#include <algorithm>

#include "det_math.hpp"

// sincosf / sincos: GNU extensions (glibc, bionic); not in MSVC's runtime
#if defined(__linux__) || defined(__ANDROID__)
#define BENCH_HAS_SINCOS 1
extern "C" void sincosf(float, float*, float*);
extern "C" void sincos(double, double*, double*);
#endif

constexpr int N = 4096;					// Inputs per loop
constexpr int REPS = 9;					// Repetitions (median)
constexpr double TARGET_S = 0.02;		// Seconds per repetition (about)

static float fa[N], fb[N];
static double da[N], db[N];
static volatile uint64_t sink;
static const float* volatile pf = fa;
static const float* volatile pf2 = fb;
static const double* volatile pd = da;
static const double* volatile pd2 = db;

// SplitMix64
static uint64_t rng_state = 42;
static uint64_t Next()
{
	uint64_t z = (rng_state += 0x9E3779B97F4A7C15ull);

	z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
	z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
	return z ^ (z >> 31);
}
static double Unit() { return (double)(Next() >> 11) * 0x1p-53; }		// [0, 1)

enum benchDist
{
	BD_PI,			// [-pi, pi]
	BD_100,			// [-100, 100]
	BD_DISC,		// atan2: (y, x) uniform in a disc of radius 10
	BD_10,			// [-10, 10]
	BD_UNIT,		// [-1, 1]
	BD_LOG,			// log-uniform 2^-10 .. 2^10
	BD_POW,			// x in [0.1, 10], y in [-4, 4]
	BD_1000			// [-1000, 1000]
};

static const char* DIST_NAMES[] = { "[-pi,pi]", "[-100,100]", "disc r=10", "[-10,10]", "[-1,1]", "2^-10..2^10",
	"x .1..10 y +-4", "[-1000,1000]" };

static void Fill(benchDist d)
{
	for (int i = 0; i < N; i++)
	{
		double a = 0, b = 0;

		switch (d)
		{
		case BD_PI: a = (2.0 * Unit() - 1.0) * 3.141592653589793; break;
		case BD_100: a = (2.0 * Unit() - 1.0) * 100.0; break;
		case BD_DISC:
			do
			{
				a = 2.0 * Unit() - 1.0;
				b = 2.0 * Unit() - 1.0;
			} while (a * a + b * b > 1.0);
			a *= 10.0;
			b *= 10.0;
			break;
		case BD_10: a = (2.0 * Unit() - 1.0) * 10.0; break;
		case BD_UNIT: a = 2.0 * Unit() - 1.0; break;
		case BD_LOG: a = exp2(20.0 * Unit() - 10.0); break;
		case BD_POW: a = 0.1 + 9.9 * Unit(); b = 8.0 * Unit() - 4.0; break;
		case BD_1000: a = (2.0 * Unit() - 1.0) * 1000.0; break;
		}
		da[i] = a;
		db[i] = b;
		fa[i] = (float)a;
		fb[i] = (float)b;
	}
}

// Median ns per call of loop(): loop runs `reps` passes over the N inputs
template <typename L>
static double Time(L loop)
{
	double t[REPS];
	int reps = 1;

	// Calibrate: passes for about TARGET_S
	for (;;)
	{
		auto t0 = std::chrono::steady_clock::now();

		loop(reps);
		double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
		if (s > TARGET_S / 4 || reps > (1 << 20))
		{
			reps = std::max(1, (int)((double)reps * TARGET_S / s));
			break;
		}
		reps *= 2;
	}
	for (int r = 0; r < REPS; r++)
	{
		auto t0 = std::chrono::steady_clock::now();

		loop(reps);
		t[r] = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() * 1e9 / ((double)reps * N);
	}
	std::sort(t, t + REPS);

	return t[REPS / 2];
}

// One-argument float / double loops
template <typename F>
static double Loop1F(F f)
{
	return Time([&](int reps)
	{
		uint32_t acc = 0;

		for (int r = 0; r < reps; r++)
		{
			const float* a = pf;		// read through a volatile pointer: the compiler cannot reuse a pass's results

			for (int i = 0; i < N; i++)
				acc ^= DetBits(f(a[i]));
		}
		sink = acc;
	});
}

template <typename F>
static double Loop1D(F f)
{
	return Time([&](int reps)
	{
		uint64_t acc = 0;

		for (int r = 0; r < reps; r++)
		{
			const double* a = pd;

			for (int i = 0; i < N; i++)
				acc ^= DetBits(f(a[i]));
		}
		sink = acc;
	});
}

template <typename F>
static double Loop2F(F f)
{
	return Time([&](int reps)
	{
		uint32_t acc = 0;

		for (int r = 0; r < reps; r++)
		{
			const float* a = pf;
			const float* b = pf2;

			for (int i = 0; i < N; i++)
				acc ^= DetBits(f(a[i], b[i]));
		}
		sink = acc;
	});
}

template <typename F>
static double Loop2D(F f)
{
	return Time([&](int reps)
	{
		uint64_t acc = 0;

		for (int r = 0; r < reps; r++)
		{
			const double* a = pd;
			const double* b = pd2;

			for (int i = 0; i < N; i++)
				acc ^= DetBits(f(a[i], b[i]));
		}
		sink = acc;
	});
}

static void Row(const char* name, benchDist d, double pf, double df, double pd, double dd)
{
	printf("  %-12s %-15s %7.2f %7.2f %5.2fx   %7.2f %7.2f %5.2fx\n", name, DIST_NAMES[d], pf, df, df / pf, pd, dd,
		dd / pd);
}

// Prevents the compiler from treating the platform call as pure and hoisting / merging it (it may not anyway)
#define PLAT1F(fn) [](float x) { return fn(x); }
#define PLAT1D(fn) [](double x) { return fn(x); }

int main()
{
	printf("det_math benchmark: ns per call, median of %d (loop over %d inputs; includes ~0.3 ns loop overhead)\n",
		REPS, N);
	printf("  %-12s %-15s %7s %7s %6s   %7s %7s %6s\n", "function", "inputs", "libm f", "det f", "ratio", "libm d",
		"det d", "ratio");
	// sin, cos, tan
	for (benchDist d : { BD_PI, BD_100 })
	{
		Fill(d);
		Row("sin", d, Loop1F(PLAT1F(sinf)), Loop1F([](float x) { return DetSin(x); }), Loop1D(PLAT1D(::sin)),
			Loop1D([](double x) { return DetSin(x); }));
		Row("cos", d, Loop1F(PLAT1F(cosf)), Loop1F([](float x) { return DetCos(x); }), Loop1D(PLAT1D(::cos)),
			Loop1D([](double x) { return DetCos(x); }));
		// sin + cos of one angle: platform separate calls vs ours
		Row("sin+cos", d, Loop1F([](float x) { return sinf(x) + cosf(x); }),
			Loop1F([](float x) { float s, c; DetSinCos(x, &s, &c); return s + c; }),
			Loop1D([](double x) { return ::sin(x) + ::cos(x); }),
			Loop1D([](double x) { double s, c; DetSinCos(x, &s, &c); return s + c; }));
#if defined(BENCH_HAS_SINCOS)
		Row("sincos(libm)", d, Loop1F([](float x) { float s, c; sincosf(x, &s, &c); return s + c; }),
			Loop1F([](float x) { float s, c; DetSinCos(x, &s, &c); return s + c; }),
			Loop1D([](double x) { double s, c; sincos(x, &s, &c); return s + c; }),
			Loop1D([](double x) { double s, c; DetSinCos(x, &s, &c); return s + c; }));
#endif
		Row("tan", d, Loop1F(PLAT1F(tanf)), Loop1F([](float x) { return DetTan(x); }), Loop1D(PLAT1D(::tan)),
			Loop1D([](double x) { return DetTan(x); }));
	}
	Fill(BD_DISC);
	Row("atan2", BD_DISC, Loop2F([](float y, float x) { return atan2f(y, x); }),
		Loop2F([](float y, float x) { return DetAtan2(y, x); }), Loop2D([](double y, double x) { return ::atan2(y, x); }),
		Loop2D([](double y, double x) { return DetAtan2(y, x); }));
	Fill(BD_10);
	Row("atan", BD_10, Loop1F(PLAT1F(atanf)), Loop1F([](float x) { return DetAtan(x); }), Loop1D(PLAT1D(::atan)),
		Loop1D([](double x) { return DetAtan(x); }));
	Fill(BD_UNIT);
	Row("asin", BD_UNIT, Loop1F(PLAT1F(asinf)), Loop1F([](float x) { return DetAsin(x); }), Loop1D(PLAT1D(::asin)),
		Loop1D([](double x) { return DetAsin(x); }));
	Row("acos", BD_UNIT, Loop1F(PLAT1F(acosf)), Loop1F([](float x) { return DetAcos(x); }), Loop1D(PLAT1D(::acos)),
		Loop1D([](double x) { return DetAcos(x); }));
	Fill(BD_10);
	Row("exp", BD_10, Loop1F(PLAT1F(expf)), Loop1F([](float x) { return DetExp(x); }), Loop1D(PLAT1D(::exp)),
		Loop1D([](double x) { return DetExp(x); }));
	Fill(BD_LOG);
	Row("log", BD_LOG, Loop1F(PLAT1F(logf)), Loop1F([](float x) { return DetLog(x); }), Loop1D(PLAT1D(::log)),
		Loop1D([](double x) { return DetLog(x); }));
	Fill(BD_POW);
	Row("pow", BD_POW, Loop2F([](float x, float y) { return powf(x, y); }),
		Loop2F([](float x, float y) { return DetPow(x, y); }), Loop2D([](double x, double y) { return ::pow(x, y); }),
		Loop2D([](double x, double y) { return DetPow(x, y); }));
	Fill(BD_1000);
	Row("cbrt", BD_1000, Loop1F(PLAT1F(cbrtf)), Loop1F([](float x) { return DetCbrt(x); }), Loop1D(PLAT1D(::cbrt)),
		Loop1D([](double x) { return DetCbrt(x); }));

	return 0;
}
