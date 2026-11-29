// *****************************************************************************************************************************
// test_det_types.cpp
// Deterministic Number Types - tests
// Checks det_types.hpp: dfloat / ddouble operators and conversions (including, at compile time, that the forbidden
// conversions do not compile), traits, numeric_limits, the self-test.
//	test_det_types                       (exit code 1 on any failure)
// Build without CMake (from the repo root):
//	g++ -std=c++20 -O2 -ffp-contract=off -Isrc tests/test_det_types.cpp -o test_det_types
// Author(s): Cory Douthat (prototype drafted with Claude)
// Copyright (c) 2026 Cory Douthat, All Rights Reserved.
// *****************************************************************************************************************************

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <cmath>
#include <limits>

#include "det_types.hpp"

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
	// [lo, hi) made from an integer and one exact scaling
	double range(double lo, double hi) { return lo + (hi - lo) * ((double)(next() >> 11) * 0x1p-53); }
};

// FNV-1a over 64-bit words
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

// -- Compile-time: what must and must not compile ------------------------------------------------------------------------

void TakesFloat(float);		// (declarations only: used in requires-expressions)
void TakesDouble(double);

template <typename T>
concept PassesAsFloat = requires(T x) { TakesFloat(x); };
template <typename T>
concept PassesAsDouble = requires(T x) { TakesDouble(x); };
template <typename T>
concept StdCos = requires(T x) { std::cos(x); };
template <typename T>
concept StdSqrt = requires(T x) { std::sqrt(x); };
template <typename T>
concept GlobalCosf = requires(T x) { ::cosf(x); };
template <typename A, typename B>
concept AddAssign = requires(A a, B b) { a += b; };
template <typename A, typename B>
concept Assign = requires(A a, B b) { a = b; };

// INTO a d-type: implicit
static_assert(std::is_convertible_v<float, dfloat> && std::is_convertible_v<double, dfloat>);
static_assert(std::is_convertible_v<int, dfloat> && std::is_convertible_v<int64_t, dfloat>);
static_assert(std::is_convertible_v<unsigned, ddouble> && std::is_convertible_v<float, ddouble>);
static_assert(!std::is_convertible_v<long double, dfloat> && !std::is_constructible_v<dfloat, long double>);
static_assert(!std::is_convertible_v<bool, dfloat>);
// OUT of a d-type: explicit only
static_assert(!std::is_convertible_v<dfloat, float> && !std::is_convertible_v<dfloat, double>);
static_assert(!std::is_convertible_v<dfloat, int> && !std::is_convertible_v<ddouble, double>);
static_assert(std::is_constructible_v<float, dfloat> && std::is_constructible_v<int, ddouble>);
static_assert(std::is_constructible_v<bool, dfloat> && !std::is_convertible_v<dfloat, bool>);
static_assert(!PassesAsFloat<dfloat> && !PassesAsDouble<dfloat> && !PassesAsDouble<ddouble>);
static_assert(PassesAsFloat<double> && PassesAsDouble<float>);		// (the built-in types, for comparison)
static_assert(!StdCos<dfloat> && !StdCos<ddouble> && !StdSqrt<dfloat> && !GlobalCosf<dfloat>);
static_assert(StdCos<float> && StdSqrt<double>);
static_assert(!Assign<float&, dfloat> && !AddAssign<float&, dfloat> && !AddAssign<double&, ddouble>);
// dfloat <-> ddouble: widening implicit, narrowing explicit
static_assert(std::is_convertible_v<dfloat, ddouble> && !std::is_convertible_v<ddouble, dfloat>);
static_assert(std::is_constructible_v<dfloat, ddouble>);
static_assert(!Assign<dfloat&, ddouble> && Assign<ddouble&, dfloat>);
static_assert(!AddAssign<dfloat&, ddouble> && AddAssign<ddouble&, dfloat> && AddAssign<dfloat&, double>);
// Mixed operations: the d-type's result
static_assert(std::is_same_v<decltype(dfloat() * 2.0), dfloat> && std::is_same_v<decltype(2 * dfloat()), dfloat>);
static_assert(std::is_same_v<decltype(dfloat() + 1.5f), dfloat> && std::is_same_v<decltype(0.5 / ddouble()), ddouble>);
static_assert(std::is_same_v<decltype(dfloat() + ddouble()), ddouble> && std::is_same_v<decltype(ddouble() - dfloat()), ddouble>);
static_assert(std::is_same_v<decltype(-dfloat()), dfloat> && std::is_same_v<decltype(dfloat() < 1), bool>);
static_assert(std::is_same_v<decltype(1.0 == ddouble()), bool> && std::is_same_v<decltype(dfloat() >= ddouble()), bool>);
// Traits
static_assert(DetNumber<dfloat> && DetNumber<ddouble> && DetNumber<const dfloat>);
static_assert(!DetNumber<float> && !DetNumber<double> && !DetNumber<int> && !DetNumber<long double>);
static_assert(NumberType<dfloat> && NumberType<float> && NumberType<int> && !NumberType<int*>);
static_assert(std::is_same_v<DetRaw<dfloat>, float> && std::is_same_v<DetRaw<ddouble>, double>);
static_assert(std::is_same_v<DetRaw<float>, float> && std::is_same_v<DetRaw<int>, int>);
static_assert(std::is_same_v<decltype(DetBits(dfloat())), uint32_t> && std::is_same_v<decltype(DetBits(ddouble())), uint64_t>);
static_assert(std::is_same_v<DetCommon<dfloat, int>, dfloat> && std::is_same_v<DetCommon<double, dfloat>, dfloat>);
static_assert(std::is_same_v<DetCommon<dfloat, ddouble>, ddouble> && std::is_same_v<DetCommon<ddouble, dfloat>, ddouble>);
// Layout
static_assert(sizeof(dfloat[7]) == sizeof(float[7]) && std::is_trivially_copyable_v<ddouble>);
static_assert(std::numeric_limits<dfloat>::is_specialized && std::numeric_limits<dfloat>::digits == 24);
static_assert(std::is_same_v<decltype(std::numeric_limits<ddouble>::max()), ddouble>);
// Constant expressions: operators, conversions, bits
static_assert(DetBits(dfloat(0.1)) == 0x3DCCCCCDu && DetBits(dfloat(0.1)) == DetBits(0.1f));
static_assert((dfloat(1) + 2) * 3 - 1.5 == dfloat(7.5) && (dfloat(7) / 2).raw() == 3.5f);
static_assert((int)dfloat(-2.75) == -2 && (double)dfloat(0.1) == (double)0.1f && (bool)dfloat(0.5) && !dfloat(0));
static_assert(DetFromBits<dfloat>(0x3F800000u) == 1 && DetFromBits<ddouble>(0x4000000000000000ull) == 2);
static_assert(dfloat(ddouble(0.1)).raw() == 0.1f && ddouble(dfloat(0.1)).raw() == (double)0.1f);
static_assert(DetTypesChecksPass());

// -- Run time: operators against the raw type ----------------------------------------------------------------------------
// The wrapper must add nothing: the bits of every d-type operation equal those of the raw operation (this file is
// built with -ffp-contract=off, so the raw operations are not fused either)

template <typename R>
static void OperatorsT(const char* type)
{
	typedef detReal<R> T;
	detRng rng{ 77 };
	bool ok[12] = { true, true, true, true, true, true, true, true, true, true, true, true };
	char buf[96];

	for (int i = 0; i < 200000; i++)
	{
		R a = (R)rng.range(-1000.0, 1000.0), b = (R)rng.range(-10.0, 10.0);
		T x = a, y = b, z;

		if (i % 7 == 0)
			b = (R)(int)rng.range(-5.0, 5.0), y = b;	// exact zeros and small integers too
		ok[0] = ok[0] && DetBits(x + y) == DetBits(R(a + b));
		ok[1] = ok[1] && DetBits(x - y) == DetBits(R(a - b));
		ok[2] = ok[2] && DetBits(x * y) == DetBits(R(a * b));
		ok[3] = ok[3] && DetBits(x / y) == DetBits(R(a / b));
		ok[4] = ok[4] && DetBits(-x) == DetBits(R(-a)) && DetBits(+x) == DetBits(a);
		z = x;	z += y;	ok[5] = ok[5] && DetBits(z) == DetBits(R(a + b));
		z = x;	z -= y;	ok[5] = ok[5] && DetBits(z) == DetBits(R(a - b));
		z = x;	z *= y;	ok[5] = ok[5] && DetBits(z) == DetBits(R(a * b));
		z = x;	z /= y;	ok[5] = ok[5] && DetBits(z) == DetBits(R(a / b));
		ok[6] = ok[6] && (x == y) == (a == b) && (x != y) == (a != b) && (x < y) == (a < b);
		ok[6] = ok[6] && (x <= y) == (a <= b) && (x > y) == (a > b) && (x >= y) == (a >= b);
		ok[7] = ok[7] && DetBits(x * y + x) == DetBits(R(R(a * b) + a));
		// mixed: the built-in operand converted first
		ok[8] = ok[8] && DetBits(x * 0.1) == DetBits(R(a * (R)0.1)) && DetBits(3 - x) == DetBits(R((R)3 - a));
		ok[9] = ok[9] && (int)x == (int)a && (double)x == (double)a && (long long)y == (long long)b && (bool)y == (b != 0);
		ok[10] = ok[10] && x.raw() == a && DetRawValue(x) == a && DetFromRaw<T>(a) == x;
		ok[11] = ok[11] && DetFromBits<T>(DetBits(x)) == x && DetBits(x) == DetBits(a);
	}
	const char* names[12] = { "+", "-", "*", "/", "unary - +", "+= -= *= /=", "comparisons", "a * b + a", "mixed",
		"conversions out", "raw", "bits" };
	for (int i = 0; i < 12; i++)
	{
		snprintf(buf, sizeof(buf), "%s operator %s = raw", type, names[i]);
		Check(ok[i], buf);
	}
	// NaN comparisons as IEEE
	T n = std::numeric_limits<T>::quiet_NaN();
	Check(!(n == n) && n != n && !(n < 1) && !(n >= 1), "NaN comparisons");
}

static void Operators()
{
	printf("Operators and conversions\n");
	int before = fails;

	OperatorsT<float>("dfloat");
	OperatorsT<double>("ddouble");
	// conversions with rounding
	Check(DetBits(dfloat(16777217)) == DetBits(16777216.0f), "int -> dfloat rounds to nearest");
	Check(dfloat(ddouble(1.0 + 0x1p-30)) == 1 && (float)ddouble(0x1p200) == INFINITY, "ddouble -> dfloat rounds");
	Check(ddouble(dfloat(0.1)).raw() == (double)0.1f, "dfloat -> ddouble exact");
	Check((int)dfloat(-2.75) == -2 && (unsigned char)dfloat(200.9) == 200, "dfloat -> integer truncates");
	Check(std::numeric_limits<dfloat>::max().raw() == std::numeric_limits<float>::max() &&
		std::numeric_limits<ddouble>::epsilon().raw() == std::numeric_limits<double>::epsilon() &&
		std::numeric_limits<dfloat>::denorm_min().raw() == std::numeric_limits<float>::denorm_min() &&
		std::numeric_limits<dfloat>::infinity().raw() == INFINITY, "numeric_limits");
	printf("  %d checks failed\n", fails - before);
}

int main()
{
	printf("det_types tests\n");
	printf("Self-test: %s (kernels %s)\n", DetTypesSelfTest() ? "PASS" : "FAIL", DetMathSelfTest() ? "PASS" : "FAIL");
	Check(DetTypesSelfTest(), "DetTypesSelfTest()");
	Check(DetMathSelfTest(), "DetMathSelfTest()");
	Operators();
	printf("%s: %d failures (%d checks)\n", fails ? "FAILED" : "PASSED", fails, checks);

	return fails ? 1 : 0;
}
