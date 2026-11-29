// *****************************************************************************************************************************
// test_det_types.cpp
// Deterministic Number Types - tests
// Checks det_types.hpp: dfloat / ddouble operators and conversions (including, at compile time, that the forbidden
// conversions do not compile), traits, numeric_limits, the maths functions (every one against the kernel or the C
// library, bit for bit; the constant-expression versions of the exact functions at their edges), the self-test.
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

// -- Maths functions -----------------------------------------------------------------------------------------------------

// Overload resolution: unqualified calls on a d-type find ours; mixed forms resolve to the d-type
template <typename T>
static T CosInTemplate(T x) { return cos(x); }
static_assert(std::is_same_v<decltype(pow(dfloat(), 2)), dfloat> && std::is_same_v<decltype(pow(2, dfloat())), dfloat>);
static_assert(std::is_same_v<decltype(pow(dfloat(), dfloat())), dfloat> && std::is_same_v<decltype(pow(ddouble(), 0.5f)), ddouble>);
static_assert(std::is_same_v<decltype(atan2(dfloat(), 0)), dfloat> && std::is_same_v<decltype(atan2(dfloat(), ddouble())), ddouble>);
static_assert(std::is_same_v<decltype(fmod(dfloat(), 1.0)), dfloat> && std::is_same_v<decltype(fmin(1, ddouble())), ddouble>);
static_assert(std::is_same_v<decltype(sqrt(dfloat())), dfloat> && std::is_same_v<decltype(abs(ddouble())), ddouble>);
static_assert(std::is_same_v<decltype(CosInTemplate(dfloat())), dfloat> && std::is_same_v<decltype(std::sqrt(2.0f)), float>);
static_assert(std::is_same_v<decltype(isnan(dfloat())), bool> && std::is_same_v<decltype(hypot(dfloat(), 3)), dfloat>);
// Constant expressions
static_assert(DetBits(sqrt(dfloat(2))) == 0x3FB504F3u && DetBits(sqrt(ddouble(2))) == 0x3FF6A09E667F3BCDull);
static_assert(floor(dfloat(-2.5)) == -3 && ceil(dfloat(-2.5)) == -2 && trunc(dfloat(-2.5)) == -2 && round(dfloat(-2.5)) == -3);
static_assert(round(ddouble(0.49999999999999994)) == 0 && round(ddouble(2.5)) == 3 && signbit(ceil(dfloat(-0.5))));
static_assert(fmod(dfloat(7.5), 2) == 1.5 && fmod(ddouble(-7.5), 2) == -1.5 && fmod(ddouble(0x1p1000), 3.0) == 1.0 && fmod(dfloat(0x1p-140), 0x1p-149 * 3) == 0x1p-148);
static_assert(DetBits(sin(dfloat(0.5))) == DetBits(DetSin(0.5f)) && DetBits(pow(ddouble(1.7), 3.3)) == 0x40170B0A6F6ECCFAull);
static_assert(fmin(dfloat(-0.0), 0) == 0 && signbit(fmin(dfloat(0.0), -0.0)) && !signbit(fmax(dfloat(-0.0), 0.0)));
static_assert(fmin(std::numeric_limits<dfloat>::quiet_NaN(), 2) == 2 && fmax(1, std::numeric_limits<ddouble>::quiet_NaN()) == 1);
static_assert(hypot(dfloat(3), 4) == 5 && hypot(ddouble(3e300), 4e300) == 5e300 && hypot(ddouble(3e-300), 4e-300) > 4.9999e-300 &&
	hypot(ddouble(3e-300), 4e-300) < 5.0001e-300);
static_assert(copysign(dfloat(2), -0.0) == -2 && isinf(std::numeric_limits<dfloat>::infinity()) && !isfinite(-std::numeric_limits<ddouble>::infinity()));

// Every function on a d-type = the kernel / C library function on the raw value, bit for bit
template <typename R>
static void FunctionsT(const char* type)
{
	typedef detReal<R> T;
	detRng rng{ 99 };
	bool ok[8] = { true, true, true, true, true, true, true, true };
	char buf[96];

	for (int i = 0; i < 100000; i++)
	{
		R a = (R)rng.range(-50.0, 50.0), b = (R)rng.range(-3.0, 3.0), u = (R)rng.range(-1.0, 1.0);
		R p = (R)rng.range(0.0, 20.0);
		T x = a, y = b, w = u, q = p, s, c;
		R rs, rc;

		ok[0] = ok[0] && DetBits(sin(x)) == DetBits(DetSin(a)) && DetBits(cos(x)) == DetBits(DetCos(a)) &&
			DetBits(tan(x)) == DetBits(DetTan(a));
		sincos(x, &s, &c);
		DetSinCos(a, &rs, &rc);
		ok[0] = ok[0] && DetBits(s) == DetBits(rs) && DetBits(c) == DetBits(rc);
		ok[1] = ok[1] && DetBits(asin(w)) == DetBits(DetAsin(u)) && DetBits(acos(w)) == DetBits(DetAcos(u)) &&
			DetBits(atan(x)) == DetBits(DetAtan(a)) && DetBits(atan2(x, y)) == DetBits(DetAtan2(a, b));
		ok[2] = ok[2] && DetBits(exp(y)) == DetBits(DetExp(b)) && DetBits(log(q)) == DetBits(DetLog(p)) &&
			DetBits(pow(q, y)) == DetBits(DetPow(p, b)) && DetBits(pow(x, 3)) == DetBits(DetPow(a, (R)3)) &&
			DetBits(cbrt(x)) == DetBits(DetCbrt(a));
		ok[3] = ok[3] && DetBits(sqrt(q)) == DetBits(std::sqrt(p)) && DetBits(fabs(x)) == DetBits(std::fabs(a)) &&
			DetBits(abs(y)) == DetBits(std::fabs(b)) && DetBits(copysign(x, y)) == DetBits(std::copysign(a, b));
		ok[4] = ok[4] && DetBits(floor(x)) == DetBits(std::floor(a)) && DetBits(ceil(x)) == DetBits(std::ceil(a)) &&
			DetBits(trunc(x)) == DetBits(std::trunc(a)) && DetBits(round(x)) == DetBits(std::round(a)) &&
			DetBits(fmod(x, y)) == DetBits(std::fmod(a, b));
		// the constant-expression versions at run time = the C library (all exact)
		ok[5] = ok[5] && DetBits(DetSqrtExactR(p)) == DetBits(std::sqrt(p)) && DetBits(DetFloorExact(b)) ==
			DetBits(std::floor(b)) && DetBits(DetCeilExact(b)) == DetBits(std::ceil(b)) && DetBits(DetTruncExact(a)) ==
			DetBits(std::trunc(a)) && DetBits(DetRoundExact(b)) == DetBits(std::round(b)) &&
			DetBits(DetFmodExact(a, b)) == DetBits(std::fmod(a, b)) && DetBits(DetFmodExact(b, u)) == DetBits(std::fmod(b, u));
		int e1, e2;
		ok[6] = ok[6] && DetBits(ldexp(x, i % 40 - 20)) == DetBits(std::ldexp(a, i % 40 - 20)) &&
			DetBits(frexp(x, &e1)) == DetBits(std::frexp(a, &e2)) && e1 == e2;
		ok[7] = ok[7] && isnan(x) == std::isnan(a) && signbit(y) == std::signbit(b) && isfinite(x) && !isinf(x);
	}
	const char* names[8] = { "sin cos tan sincos", "asin acos atan atan2", "exp log pow cbrt", "sqrt fabs abs copysign",
		"floor ceil trunc round fmod", "constexpr versions = C library", "ldexp frexp", "isnan signbit isfinite isinf" };
	for (int i = 0; i < 8; i++)
	{
		snprintf(buf, sizeof(buf), "%s %s = raw", type, names[i]);
		Check(ok[i], buf);
	}
}

// Exact functions at their edges: constant-expression version = C library, bit for bit
template <typename R>
static void ExactEdgesT(const char* type)
{
	typedef detRawInfo<R> I;
	const R inf = std::numeric_limits<R>::infinity(), nan = std::numeric_limits<R>::quiet_NaN();
	const R mn = std::numeric_limits<R>::min(), dm = std::numeric_limits<R>::denorm_min();
	const R mx = std::numeric_limits<R>::max();
	const R v[] = { 0, -(R)0, (R)0.5, -(R)0.5, (R)1.5, -(R)2.5, (R)0.49999997, (R)1 - std::numeric_limits<R>::epsilon() / 2,
		(R)((uint64_t)1 << I::MANT), -(R)((uint64_t)1 << I::MANT) - (R)1, (R)((uint64_t)1 << I::MANT) / 2 + (R)0.5, mn, -mn,
		dm, -dm * 3, mx, -mx, inf, -inf, (R)3, (R)7, (R)1e-30, (R)1e30, (R)0.1 };
	bool ok = true, ok_nan = true;
	char buf[96];

	for (R a : v)
	{
		ok = ok && DetBits(DetFloorExact(a)) == DetBits(std::floor(a)) && DetBits(DetCeilExact(a)) == DetBits(std::ceil(a)) &&
			DetBits(DetTruncExact(a)) == DetBits(std::trunc(a)) && DetBits(DetRoundExact(a)) == DetBits(std::round(a));
		if (a >= 0)
			ok = ok && DetBits(DetSqrtExactR(a)) == DetBits(std::sqrt(a));
		for (R b : v)
		{
			R f1 = DetFmodExact(a, b), f2 = std::fmod(a, b);

			if (std::isnan(f2))
				ok_nan = ok_nan && std::isnan(f1);
			else
				ok = ok && DetBits(f1) == DetBits(f2);
			ok = ok && DetBits(fmin(detReal<R>(a), b)) == DetBits(std::fmin(a, b) == 0 && a == b ?
				(std::signbit(a) ? a : b) : std::fmin(a, b));
			ok = ok && DetBits(fmax(detReal<R>(a), b)) == DetBits(std::fmax(a, b) == 0 && a == b ?
				(std::signbit(a) ? b : a) : std::fmax(a, b));
		}
		ok_nan = ok_nan && std::isnan(DetFmodExact(nan, a)) && std::isnan(DetFmodExact(a, nan)) && isnan(sqrt(detReal<R>(-1)));
	}
	snprintf(buf, sizeof(buf), "%s floor ceil trunc round sqrt fmod fmin fmax edges = C library", type);
	Check(ok, buf);
	snprintf(buf, sizeof(buf), "%s NaN results", type);
	Check(ok_nan, buf);
	// hypot: within 1 ulp of the C library's (not exact - not expected to be the same bits)
	detRng rng{ 5 };
	bool ok_h = true;
	for (int i = 0; i < 100000; i++)
	{
		R a = (R)rng.range(-1e3, 1e3), b = (R)rng.range(-1e3, 1e3);
		R h = hypot(detReal<R>(a), b).raw(), r = std::hypot(a, b);

		ok_h = ok_h && std::fabs(h - r) <= std::nextafter(r, inf) - r;
	}
	snprintf(buf, sizeof(buf), "%s hypot within 1 ulp of the C library", type);
	Check(ok_h, buf);
	Check(hypot(detReal<R>(inf), nan) == inf && isnan(hypot(detReal<R>(1), nan)), "hypot specials");
}

static void Functions()
{
	printf("Maths functions\n");
	int before = fails;

	FunctionsT<float>("dfloat");
	FunctionsT<double>("ddouble");
	ExactEdgesT<float>("float");
	ExactEdgesT<double>("double");
	Check(DetBits(CosInTemplate(0.5f)) == DetBits(std::cos(0.5f)) && DetBits(CosInTemplate(0.5)) == DetBits(std::cos(0.5)),
		"unqualified cos(float / double) in a template: the C library's");
	Check(DetBits(CosInTemplate(dfloat(0.5))) == DetBits(DetCos(0.5f)), "unqualified cos(dfloat) in a template: ours");
	printf("  %d checks failed\n", fails - before);
}

int main()
{
	printf("det_types tests\n");
	printf("Self-test: %s (kernels %s)\n", DetTypesSelfTest() ? "PASS" : "FAIL", DetMathSelfTest() ? "PASS" : "FAIL");
	Check(DetTypesSelfTest(), "DetTypesSelfTest()");
	Check(DetMathSelfTest(), "DetMathSelfTest()");
	Operators();
	Functions();
	printf("%s: %d failures (%d checks)\n", fails ? "FAILED" : "PASSED", fails, checks);

	return fails ? 1 : 0;
}
