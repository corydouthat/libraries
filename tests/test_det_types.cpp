// *****************************************************************************************************************************
// test_det_types.cpp
// Deterministic Number Types - tests
// Checks det_types.hpp: dfloat / ddouble operators and conversions (including, at compile time, that the forbidden
// conversions do not compile), traits, numeric_limits, the maths functions (every one against the kernel or the C
// library, bit for bit; the constant-expression versions of the exact functions at their edges), Vec / Mat / Quat /
// math_misc instantiated on dfloat and ddouble (against float / double, against the same operations by hand, and a
// FINGERPRINT of the exact bits, the same on every platform), a constant-expression Vec2<dfloat> rotation, the self-test.
//	test_det_types                       (exit code 1 on any failure)
//	test_det_types --dump                + every template result (to find the one that differs)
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
#include "vec.hpp"
#include "mat.hpp"
#include "quat.hpp"
#include "math_misc.hpp"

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

// Plain float / double contracted in this build (no -ffp-contract=off)? Then the checks against plain float code
// (not the d-types) cannot hold, and are skipped with a note
static bool plain_fused = false;

static bool PlainFused()
{
	volatile float va = 0x1.000002p0f, vb = 0x1.fffffcp-1f;
	volatile double wa = 0x1.0000000000001p0, wb = 0x1.fffffffffffffp-1;
	float a = va, b = vb;
	double c = wa, d = wb;
	float t = a * b - 1.0f;
	double u = c * d - 1.0;

	return t != 0.0f || u != 0.0;
}

// CheckPlain()
// Check() of a comparison with plain float / double code: skipped where that code is contracted
static void CheckPlain(bool ok, const char* what)
{
	if (plain_fused)
		printf("  [skip] %s (plain float / double is contracted in this build)\n", what);
	else
		Check(ok, what);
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
		if (i == 7)
			CheckPlain(ok[i], buf);
		else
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

// -- Templates: Vec, Mat, Quat, math_misc on d-types ---------------------------------------------------------------------

// Conversions between instantiations follow the element type: out of a d-type explicit only
static_assert(!std::is_convertible_v<Vec2<dfloat>, Vec2f> && std::is_constructible_v<Vec2f, Vec2<dfloat>>);
static_assert(std::is_convertible_v<Vec2f, Vec2<dfloat>> && std::is_convertible_v<Vec2d, Vec2f>);	// (unchanged)
static_assert(!std::is_convertible_v<Vec3<ddouble>, Vec3d> && std::is_constructible_v<Vec3d, Vec3<ddouble>>);
static_assert(!std::is_convertible_v<Vec4<dfloat>, Vec4f> && std::is_constructible_v<Vec4f, Vec4<dfloat>>);
static_assert(!std::is_convertible_v<Quat<dfloat>, Quatf> && std::is_constructible_v<Quatf, Quat<dfloat>>);
static_assert(!std::is_convertible_v<Mat3<dfloat>, Mat3f> && std::is_constructible_v<Mat3f, Mat3<dfloat>>);
static_assert(!std::is_convertible_v<Vec2<ddouble>, Vec2<dfloat>> && std::is_convertible_v<Vec2<dfloat>, Vec2<ddouble>>);
static_assert(!Assign<Vec2f&, Vec2<dfloat>> && !Assign<Vec3f&, Vec3<dfloat>> && !Assign<Vec4f&, Vec4<dfloat>>);
static_assert(!Assign<Quatf&, Quat<dfloat>> && !Assign<Mat2f&, Mat2<dfloat>> && !Assign<Mat3f&, Mat3<dfloat>> &&
	!Assign<Mat4f&, Mat4<dfloat>>);
static_assert(Assign<Vec2f&, Vec2d> && Assign<Mat3f&, Mat3d> && Assign<Vec2<dfloat>&, Vec2f> && Assign<Quatd&, Quatf>);
template <typename A, typename B>
concept Multiplies = requires(A a, B b) { a * b; };
static_assert(!Multiplies<dfloat, Vec2f> && !Multiplies<Vec2f, dfloat> && !Multiplies<dfloat, Vec3f>);
static_assert(Multiplies<float, Vec2<dfloat>> && Multiplies<Vec3<dfloat>, double> && Multiplies<double, Vec2f>);
static_assert(!std::is_convertible_v<Vec2<dfloat>, Vec2i> && std::is_trivially_copyable_v<Vec2<dfloat>>);

// Element constructors: one type each (non-template, mixed arguments convert to T) beside the template (sT, sT ...)
template <typename V, typename... A>
concept Constructs = requires(A... a) { V(a...); };
template <typename V, typename... A>
concept ListInits = requires(A... a, void (*f)(V)) { f({ a... }); };
static_assert(Constructs<Vec2<dfloat>, float, dfloat> && ListInits<Vec2<dfloat>, float, dfloat> && Constructs<Vec2<dfloat>, int, double>);
static_assert(Constructs<Vec3<dfloat>, float, dfloat, int> && Constructs<Vec4<ddouble>, float, dfloat, int, double>);
static_assert(Constructs<Vec2f, float, double> && Constructs<Vec2f, int, double> && Constructs<Vec3d, float, int, double>);
static_assert(Constructs<Vec2<int>, float, int> && Vec2<int>(1.5f, 2).x == 1);		// (as Vec2<int>(1.5f, 2.5f) always did)
// out of a d-type: still explicit only - mixed with a built-in not at all, both d-types by direct initialisation only
static_assert(!Constructs<Vec2f, dfloat, float> && !Constructs<Vec2f, float, dfloat> && !Constructs<Vec3f, float, dfloat, int>);
static_assert(!Constructs<Vec4f, dfloat, float, float, float> && !Constructs<Vec2<dfloat>, ddouble, float>);
static_assert(Constructs<Vec2f, dfloat, dfloat> && !ListInits<Vec2f, dfloat, dfloat> && !ListInits<Vec2<dfloat>, ddouble, ddouble>);
static_assert(Vec2f((float)dfloat(1), 2.0f).x == 1 && Vec2f((float)dfloat(1), (float)dfloat(2)).y == 2);	// (with explicit casts)
constexpr Vec2<dfloat> MIXED_C(0.0f, dfloat(2.5));
static_assert(MIXED_C.x == 0 && MIXED_C.y == 2.5 && Vec2<dfloat>(1, 2).y == 2 && Vec2f(1, 2.5).y == 2.5f);
static_assert(std::is_same_v<decltype(Vec3<dfloat>::cross(Vec3<dfloat>(), Vec3<dfloat>())), Vec3<dfloat>>);

// Constant expression: a Vec2<dfloat> rotated by sincos, at compile time
constexpr Vec2<dfloat> RotateC(Vec2<dfloat> p, dfloat a)
{
	dfloat s = 0, c = 0;

	sincos(a, &s, &c);
	return p * c + Vec2<dfloat>(-p.y, p.x) * s;
}
constexpr float RotateRawX(float x, float y, float a)
{
	float s = 0, c = 0;

	DetSinCos(a, &s, &c);
	return x * c + -y * s;
}
constexpr Vec2<dfloat> ROT_C = RotateC(Vec2<dfloat>(3, 4), 0.5);
static_assert(DetBits(ROT_C.x) == 0x3F370D38u && DetBits(ROT_C.y) == 0x409E5AFDu);
static_assert(DetBits(ROT_C.x) == DetBits(RotateRawX(3, 4, 0.5f)));
static_assert(ROT_C.len() > 4.9999 && ROT_C.len() < 5.0001 && (ROT_C * Vec2<dfloat>(1, 0)) == ROT_C.x && (Vec2<dfloat>(1, 0) % ROT_C) == ROT_C.y);

// Results of every member that uses a maths function, as raw doubles (for comparison) and hashed bits (fingerprint)
template <typename T>
struct detResults
{
	double v[400];
	int n = 0;
	detHash hash;

	void add(T x)
	{
		v[n++] = (double)x;
		hash.add((uint64_t)DetBits(DetRaw<T>(x)));
	}
	void add(const Vec2<T>& a) { add(a.x); add(a.y); }
	void add(const Vec3<T>& a) { add(a.x); add(a.y); add(a.z); }
	void add(const Quat<T>& q) { add(q.a); add(q.b); add(q.c); add(q.d); }
	void add(const Mat2<T>& m) { for (int i = 0; i < 4; i++) add(m.getData()[i]); }
	void add(const Mat3<T>& m) { for (int i = 0; i < 9; i++) add(m.getData()[i]); }
	void add(const Mat4<T>& m) { for (int i = 0; i < 16; i++) add(m.getData()[i]); }
};

template <typename T>
static void TemplateResults(detResults<T>* r)
{
	Vec2<T> a(T(3.25), T(-1.5)), b(T(-0.75), T(2.5));
	Vec3<T> p(T(1.5), T(-2.25), T(0.5)), q(T(-0.5), T(1.25), T(2.0)), axis(T(0.3), T(-0.4), T(0.7));
	T x1, x2;

	// Vec2, Vec3, Vec4
	r->add(a.len());	r->add(a.norm());	r->add(a.angle());	r->add(a.angle(b));	r->add(Vec2<T>::angle(b, a));
	r->add(Vec2<T>(1, 0).angle(Vec2<T>(1, 0)));	r->add(Vec2<T>(1, 0).angle(Vec2<T>(-1, 0)));
	r->add(p.len());	r->add(p.norm());	r->add(p.angle(q));	r->add(p % q);	r->add(Vec3<T>::perpendicular(p, q));
	r->add(Vec3<T>::perpendicular(p, p * T(2)));	r->add(Vec4<T>(p, T(1.5)).len());	r->add(Vec4<T>(p, 2).norm().xyz());
	// Mat2, Mat3, Mat4
	r->add(Mat2<T>::rot(T(0.7)));	r->add(Mat2<T>::rot(T(-2.9)) * a);	r->add(Mat2<T>::rot(T(1.1)).inv());
	r->add(Mat3<T>::transf(T(0.4), T(2), T(-3)));	r->add(Mat3<T>::transf(T(0.4), T(2), T(-3)) * a);
	r->add(Mat3<T>::rot(axis));	r->add(Mat3<T>::rot(T(1.3), axis.norm()));	r->add(Mat3<T>::rot(p, q));
	r->add(Mat3<T>::rot(p, -p));	r->add(Mat3<T>::rot(axis).inv());	r->add(Mat3<T>::rot(axis).det());
	Mat3<T> rot, m = Mat3<T>::rot(axis) * Mat3<T>::scale(Vec3<T>(T(2), T(3), T(0.5)));
	Vec3<T> scale;
	m.decomposeRotScale(&rot, &scale);
	r->add(rot);	r->add(scale);	r->add(Mat3<T>::chgBasis(m, Mat3<T>::rot(q)));
	r->add(Mat4<T>::projPerspective(T(1.2), T(16.0 / 9.0), T(0.1), T(100), false));
	r->add(Mat4<T>::projPerspective(T(0.9), T(1.5), T(0.5), T(50), true));
	r->add(Mat4<T>::projOrtho(T(-2), T(3), T(-1), T(4), T(0.1), T(10)));	r->add(Mat4<T>::transf(Mat3<T>::rot(axis), p).inv());
	// Quat
	Quat<T> qa(T(0.9), axis), qb(T(-2.1), q), qc = Quat<T>::fromEuler(p);
	r->add(qa);	r->add(qb);	r->add(qc);	r->add(qa.toEuler());	r->add(qb.toEuler());	r->add(qa * qb);
	r->add(qa.rotate(p));	r->add(qa * q);	r->add(qa.qexp());	r->add(qa.qln());	r->add(qa.qpow(T(0.3)));
	r->add(Quat<T>::slerp(qa, qb, T(0.25)));	r->add(Quat<T>::slerp(qa, qc, T(0.8)));	r->add(qb.norm());	r->add(qb.unit());
	r->add(Mat3<T>::rot(qa));	r->add(Quat<T>::fromMat3(Mat3<T>::rot(qa)));	r->add(Quat<T>::fromMat3(Mat3<T>::rot(T(3), axis.norm())));
	r->add(Mat4<T>::transf(qb, p));
	// math_misc
	r->add(SolveQuadratic(T(1.5), T(-4), T(-2.5), &x1, &x2) ? x1 : T(0));	r->add(x2);
	T A[25], B[5], X[5];
	for (int i = 0; i < 25; i++)
		A[i] = T((i * 7 % 11) - 5) * T(0.5) + (i % 6 == 0 ? T(4) : T(0));
	for (int i = 0; i < 5; i++)
		B[i] = T(i) - T(1.5);
	r->add(Determinant(A, 5));
	r->add(SolveGaussElim(A, B, 5, X) ? X[4] : T(0));	r->add(X[0]);	r->add(X[2]);
	r->add(SolveCramer(A, B, 4, X) ? X[1] : T(0));
	r->add(CalcTriangleArea(p, q, axis));	r->add(CalcBarycentricCoefficients(p * T(0.3), p, q, axis));
	Vec3<T> centre;
	r->add(CalcTriangleBoundSphere(p, q, axis, &centre));	r->add(centre);	r->add(clamp(T(1.7), T(-1), T(1)));
	ArrayMat<T> am(3, 3, T(2.5));
	am.set(1, 1, T(-0.5));
	r->add((am * am).get(1, 1));	r->add(ArrayMat<T>::dotProduct(am, am));	r->add(isnan(am.get(5, 5)) ? T(1) : T(0));
}

// The same operations by hand on the raw type with the det_math kernels: the wrapper adds nothing
template <typename R>
static bool ByHandSame()
{
	typedef detReal<R> T;
	bool ok = true;
	R th = (R)0.7;
	Mat2<T> m2 = Mat2<T>::rot(T(th));
	Vec2<T> a(T(3.25), T(-1.5)), b(T(-0.75), T(2.5));
	Vec3<T> axis(T(0.3), T(-0.4), T(0.7));
	R ax = (R)3.25, ay = (R)-1.5, bx = (R)-0.75, by = (R)2.5;

	ok = ok && DetBits(m2.get(0, 0)) == DetBits(DetCos(th)) && DetBits(m2.get(0, 1)) == DetBits(DetSin(th));
	ok = ok && DetBits(m2.get(1, 0)) == DetBits(-DetSin(th)) && DetBits(m2.get(1, 1)) == DetBits(DetCos(th));
	ok = ok && DetBits(a.angle()) == DetBits(DetAtan2(ay, ax)) && DetBits(a.len()) == DetBits(std::sqrt(ax * ax + ay * ay));
	R den = std::sqrt(ax * ax + ay * ay) * std::sqrt(bx * bx + by * by);
	ok = ok && DetBits(a.angle(b)) == DetBits(DetAcos((ax * bx + ay * by) / den));
	// Quat from axis-angle: cos / sin of the half angle, the normalised axis
	R n = std::sqrt((R)0.3 * (R)0.3 + (R)-0.4 * (R)-0.4 + (R)0.7 * (R)0.7);
	R h = (R)0.9 / 2, s = DetSin(h);
	Quat<T> q(T(0.9), axis);
	ok = ok && DetBits(q.a) == DetBits(DetCos(h)) && DetBits(q.b) == DetBits(s * ((R)0.3 / n)) &&
		DetBits(q.c) == DetBits(s * ((R)-0.4 / n)) && DetBits(q.d) == DetBits(s * ((R)0.7 / n));
	// toEuler roll: atan2(2 (a b + c d), 1 - 2 (b^2 + c^2))
	R qa = q.a.raw(), qb = q.b.raw(), qc = q.c.raw(), qd = q.d.raw();
	R roll = DetAtan2((R)2 * (qa * qb + qc * qd), (R)1 - (R)2 * (qb * qb + qc * qc));
	R pitch = DetAsin((R)2 * (qa * qc - qd * qb));
	ok = ok && DetBits(q.toEuler().x) == DetBits(roll) && DetBits(q.toEuler().y) == DetBits(pitch);
	// Perspective: f = 1 / tan(fov / 2)
	Mat4<T> pm = Mat4<T>::projPerspective(T(1.2), T(1.5), T(0.1), T(100), false);
	R f = (R)1 / DetTan((R)1.2 / (R)2);
	ok = ok && DetBits(pm.get(0, 0)) == DetBits(f / (R)1.5) && DetBits(pm.get(1, 1)) == DetBits(f);

	return ok;
}

// Members that did not compile before (any T): Quat::rotMat3 / rotMat4, Quat::similar, Mat3::decomposeRotScale into
// matrices, static Vec3::cross
template <typename T>
static bool Close(const Mat3<T>& m, const Mat3<T>& n, T tol)
{
	for (int i = 0; i < 9; i++)
		if (!(fabs(m.getData()[i] - n.getData()[i]) <= tol))
			return false;
	return true;
}

template <typename T>
static bool Close(const Vec3<T>& a, const Vec3<T>& b, T tol)
{
	return fabs(a.x - b.x) <= tol && fabs(a.y - b.y) <= tol && fabs(a.z - b.z) <= tol;
}

template <typename T>
static void FixedMembersT(const char* name)
{
	char what[128];
	T tol = sizeof(DetRaw<T>) == 4 ? T(1e-5) : T(1e-13);
	Vec3<T> p(T(1.5), T(-2.25), T(0.5)), q(T(-0.5), T(1.25), T(2.0)), axis(T(0.3), T(-0.4), T(0.7));
	Quat<T> qa(T(0.9), axis.norm()), qb(T(-2.1), q.norm());
	Mat3<T> ra = qa.rotMat3(), rb = qb.rotMat();
	Mat4<T> ra4 = qa.rotMat4();
	bool ok = Close(ra * p, qa.rotate(p), tol) && Close(ra * q, qa.rotate(q), tol) && Close(rb * p, qb.rotate(p), tol);

	snprintf(what, sizeof(what), "Quat<%s>::rotMat3() * v = rotate(v)", name);
	Check(ok, what);
	ok = ra4.getSub() == ra && ra4.get(3, 3) == 1;
	for (int i = 0; i < 3; i++)
		ok = ok && ra4.get(3, i) == 0 && ra4.get(i, 3) == 0;
	snprintf(what, sizeof(what), "Quat<%s>::rotMat4() = rotMat3() in a 4x4", name);
	Check(ok, what);

	Mat3<T> rot, scale, m = Mat3<T>::rot(axis) * Mat3<T>::scale(Vec3<T>(T(2), T(3), T(0.5)));
	m.decomposeRotScale(&rot, &scale);
	ok = Close(rot, Mat3<T>::rot(axis), tol) && Close(scale, Mat3<T>::scale(Vec3<T>(T(2), T(3), T(0.5))), tol) &&
		Close(rot * scale, m, tol * 4);
	snprintf(what, sizeof(what), "Mat3<%s>::decomposeRotScale(rot, scale matrix): rot * scale recomposes", name);
	Check(ok, what);

	snprintf(what, sizeof(what), "Vec3<%s>::cross(a, b) = a %% b", name);
	Check(Vec3<T>::cross(p, q) == p % q && Vec3<T>::cross(q, p) == q % p, what);

	Quat<T> near_up(qa.a, qa.b + T(0.005), qa.c, qa.d), near_down(qa.a, qa.b, qa.c - T(0.005), qa.d);
	Quat<T> far_up(qa.a + T(0.1), qa.b, qa.c, qa.d), far_down(qa.a, qa.b, qa.c, qa.d - T(0.1));
	ok = qa.similar(qa) && qa.similar(near_up) && qa.similar(near_down) && !qa.similar(far_up) && !qa.similar(far_down) &&
		!qa.similar(qa * T(-1)) && qa.similar(far_up, T(0.2)) && !qa.similar(qb);
	snprintf(what, sizeof(what), "Quat<%s>::similar: equal, nearly equal (either side), different, -q (not similar)", name);
	Check(ok, what);
}

// Expected fingerprints of TemplateResults (GCC -O2 x86-64; every platform must give these)
static const uint64_t EXPECTED_TEMPLATES_F = 0x2ac1ac96d6892405ull;
static const uint64_t EXPECTED_TEMPLATES_D = 0x17f039d102384916ull;
uint64_t templates_hash_f = 0, templates_hash_d = 0;
static bool dump = false;

static void Templates()
{
	printf("Templates (Vec, Mat, Quat, math_misc)\n");
	int before = fails;
	static detResults<dfloat> rdf;
	static detResults<float> rf;
	static detResults<ddouble> rdd;
	static detResults<double> rd;
	bool ok_f = true, ok_d = true;
	double worst_f = 0, worst_d = 0;

	TemplateResults(&rdf);
	TemplateResults(&rf);
	TemplateResults(&rdd);
	TemplateResults(&rd);
	Check(rdf.n == rf.n && rdd.n == rd.n && rdf.n == rdd.n, "same number of results");
	if (dump)
		for (int i = 0; i < rdf.n; i++)
			printf("  R %3d %a %a\n", i, rdf.v[i], rdd.v[i]);
	// against the float / double instantiation: relative to the result's scale (1 where smaller)
	for (int i = 0; i < rdf.n; i++)
	{
		double ef = std::fabs(rdf.v[i] - rf.v[i]) / std::fmax(1.0, std::fabs(rf.v[i]));
		double ed = std::fabs(rdd.v[i] - rd.v[i]) / std::fmax(1.0, std::fabs(rd.v[i]));

		worst_f = std::fmax(worst_f, ef);
		worst_d = std::fmax(worst_d, ed);
		if (!(ef <= 1e-5))
		{
			printf("  result %d: dfloat %.9g float %.9g\n", i, rdf.v[i], rf.v[i]);
			ok_f = false;
		}
		if (!(ed <= 1e-13))
		{
			printf("  result %d: ddouble %.17g double %.17g\n", i, rdd.v[i], rd.v[i]);
			ok_d = false;
		}
	}
	printf("  %d results each; largest difference from the float / double instantiation: dfloat %.3g, ddouble %.3g\n",
		rdf.n, worst_f, worst_d);
	CheckPlain(ok_f, "Vec / Mat / Quat <dfloat> within 1e-5 of <float>");
	CheckPlain(ok_d, "Vec / Mat / Quat <ddouble> within 1e-13 of <double>");
	CheckPlain(ByHandSame<float>(), "dfloat members = the same operations by hand on float with the kernels");
	CheckPlain(ByHandSame<double>(), "ddouble members = the same operations by hand on double with the kernels");
	// conversions at the boundary
	Vec2<dfloat> vd(dfloat(0.1), dfloat(2));
	Vec2f vf(vd);
	Mat3f mf(Mat3<dfloat>::rot(Vec3<dfloat>(0.1, 0.2, 0.3)));
	Check(vf.x == 0.1f && vf.y == 2 && mf.get(2, 2) == Mat3<dfloat>::rot(Vec3<dfloat>(0.1, 0.2, 0.3)).get(2, 2).raw(),
		"explicit conversion Vec2<dfloat> -> Vec2f, Mat3<dfloat> -> Mat3f");
	FixedMembersT<float>("float");
	FixedMembersT<double>("double");
	FixedMembersT<dfloat>("dfloat");
	FixedMembersT<ddouble>("ddouble");
	templates_hash_f = rdf.hash.h;
	templates_hash_d = rdd.hash.h;
	printf("  FP templates dfloat  %016llx %s\n", (unsigned long long)templates_hash_f, EXPECTED_TEMPLATES_F == 0 ?
		"(no expected value)" : EXPECTED_TEMPLATES_F == templates_hash_f ? "SAME" : "DIFFERENT");
	printf("  FP templates ddouble %016llx %s\n", (unsigned long long)templates_hash_d, EXPECTED_TEMPLATES_D == 0 ?
		"(no expected value)" : EXPECTED_TEMPLATES_D == templates_hash_d ? "SAME" : "DIFFERENT");
	if (EXPECTED_TEMPLATES_F != 0)
		Check(EXPECTED_TEMPLATES_F == templates_hash_f, "fingerprint templates dfloat");
	if (EXPECTED_TEMPLATES_D != 0)
		Check(EXPECTED_TEMPLATES_D == templates_hash_d, "fingerprint templates ddouble");
	printf("  %d checks failed\n", fails - before);
}

int main(int argc, char** argv)
{
	dump = argc > 1 && strcmp(argv[1], "--dump") == 0;
	plain_fused = PlainFused();
	printf("det_types tests\n");
	if (plain_fused)
		printf("Note: plain float / double a * b - c is contracted in this build (no -ffp-contract=off)\n");
	printf("Self-test: %s (kernels %s)\n", DetTypesSelfTest() ? "PASS" : "FAIL", DetMathSelfTest() ? "PASS" : "FAIL");
	Check(DetTypesSelfTest(), "DetTypesSelfTest()");
	Check(DetMathSelfTest(), "DetMathSelfTest()");
	Operators();
	Functions();
	Templates();
	printf("%s: %d failures (%d checks)\n", fails ? "FAILED" : "PASSED", fails, checks);

	return fails ? 1 : 0;
}
