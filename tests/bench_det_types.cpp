// *****************************************************************************************************************************
// bench_det_types.cpp
// Deterministic Number Types - benchmark
// The cost of the wrapper: Vec2<dfloat> against Vec2<float> (and ddouble against double) in the same template code -
// dot products, rotations by a precomputed sin / cos, a small integration loop - ns per element, median of 9.
// (The maths functions themselves: bench_det_math.)
// Build without CMake (from the repo root):
//	g++ -std=c++20 -O3 -ffp-contract=off -Isrc tests/bench_det_types.cpp -o bench_det_types
// Author(s): Cory Douthat (prototype drafted with Claude)
// Copyright (c) 2026 Cory Douthat, All Rights Reserved.
// *****************************************************************************************************************************

#include <cstdio>
#include <cstdint>
#include <chrono>
#include <algorithm>

#include "det_types.hpp"
#include "vec.hpp"

constexpr int N = 1024;					// Elements per pass (in L1 cache)
constexpr int REPS = 9;					// Repetitions (median)
constexpr double TARGET_S = 0.02;		// Seconds per repetition (about)

static volatile uint64_t sink;

// SplitMix64
static uint64_t rng_state = 42;
static double Unit()
{
	uint64_t z = (rng_state += 0x9E3779B97F4A7C15ull);

	z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
	z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
	return (double)((z ^ (z >> 31)) >> 11) * 0x1p-53;
}

template <typename T>
struct benchData
{
	Vec2<T> a[N], b[N], pos[N], vel[N];
	T c[N], s[N];

	void fill()
	{
		rng_state = 42;
		for (int i = 0; i < N; i++)
		{
			a[i] = Vec2<T>(T(Unit() * 2 - 1), T(Unit() * 2 - 1));
			b[i] = Vec2<T>(T(Unit() * 2 - 1), T(Unit() * 2 - 1));
			pos[i] = Vec2<T>(T(Unit() * 100), T(Unit() * 100));
			vel[i] = Vec2<T>(T(Unit() * 10 - 5), T(Unit() * 10 - 5));
			double th = Unit() * 6.283185307179586;
			c[i] = T(1 - th * th / 2);		// any values: the loop only multiplies
			s[i] = T(th - th * th * th / 6);
		}
	}
};

// One pass of each kernel; returns something depending on every result
template <typename T>
static T Dot(benchData<T>& d)
{
	T sum = 0;

	for (int i = 0; i < N; i++)
		sum += d.a[i] * d.b[i];
	return sum;
}

template <typename T>
static T Rotate(benchData<T>& d)
{
	for (int i = 0; i < N; i++)
	{
		Vec2<T> v = d.a[i];

		d.b[i] = Vec2<T>(d.c[i] * v.x - d.s[i] * v.y, d.s[i] * v.x + d.c[i] * v.y);
	}
	return d.b[N / 2].x;
}

template <typename T>
static T Integrate(benchData<T>& d)
{
	const T dt = T(1.0 / 60.0), damp = T(0.999);
	const Vec2<T> g(T(0), T(-9.81));

	for (int i = 0; i < N; i++)
	{
		Vec2<T> acc = g - d.vel[i] * T(0.05) * d.vel[i].len();	// gravity, quadratic drag

		d.vel[i] = (d.vel[i] + acc * dt) * damp;
		d.pos[i] += d.vel[i] * dt;
		if (d.pos[i].y < T(0))
		{
			d.pos[i].y = -d.pos[i].y;
			d.vel[i].y = -d.vel[i].y * T(0.8);
		}
	}
	return d.pos[N / 3].x;
}

// ns per element of fn, median of REPS
template <typename T>
static double Time(T (*fn)(benchData<T>&), benchData<T>& d)
{
	double t[REPS];
	int passes = 1;

	d.fill();
	for (;;)
	{
		auto t0 = std::chrono::steady_clock::now();
		for (int p = 0; p < passes; p++)
			sink = sink + (uint64_t)DetBits(DetRawValue(fn(d)));
		double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
		if (sec > TARGET_S / 4)
		{
			passes = std::max(1, (int)(passes * TARGET_S / sec));
			break;
		}
		passes *= 2;
	}
	for (int r = 0; r < REPS; r++)
	{
		d.fill();
		auto t0 = std::chrono::steady_clock::now();
		for (int p = 0; p < passes; p++)
			sink = sink + (uint64_t)DetBits(DetRawValue(fn(d)));
		t[r] = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() * 1e9 / ((double)passes * N);
	}
	std::sort(t, t + REPS);
	return t[REPS / 2];
}

static benchData<float> df;
static benchData<dfloat> ddf;
static benchData<double> dd;
static benchData<ddouble> ddd;

template <typename A, typename B>
static void Row(const char* name, double ta, double tb, double tc, double td)
{
	printf("  %-12s %8.3f %8.3f %6.2fx   %8.3f %8.3f %6.2fx\n", name, ta, tb, tb / ta, tc, td, td / tc);
}

int main()
{
	printf("det_types benchmark: ns per element (median of %d), %d elements per pass\n", REPS, N);
	printf("  %-12s %8s %8s %7s   %8s %8s %7s\n", "", "float", "dfloat", "ratio", "double", "ddouble", "ratio");
	Row<float, dfloat>("dot", Time(Dot<float>, df), Time(Dot<dfloat>, ddf), Time(Dot<double>, dd), Time(Dot<ddouble>, ddd));
	Row<float, dfloat>("rotate", Time(Rotate<float>, df), Time(Rotate<dfloat>, ddf), Time(Rotate<double>, dd),
		Time(Rotate<ddouble>, ddd));
	Row<float, dfloat>("integrate", Time(Integrate<float>, df), Time(Integrate<dfloat>, ddf), Time(Integrate<double>, dd),
		Time(Integrate<ddouble>, ddd));
	printf("(sink %llu)\n", (unsigned long long)(sink & 1));

	return 0;
}
